function [out] = getWeather(City, varargin)
%getWeather Download hourly weather data, compute robust indicators, EMAs and identify anomalies
%   Downloads surface variables from Open-Meteo, computes Exponential Moving Averages 
%   for temperatures, and uses robust Mahalanobis distances to flag anomalous weather.

%% Input parsing
if nargin < 1, error('City name is required.'); end

p = inputParser;
p.FunctionName = 'getWeather';
addRequired(p,'City', @(x) ischar(x) || isstring(x));
validLast = {'1wk','1mo','3mo','6mo','1y','2y','5y','10y'};
addParameter(p,'LastPeriod','1mo', @(x) any(validatestring(char(string(x)), validLast)));
addParameter(p,'plots', true, @(x) islogical(x) || isnumeric(x));
addParameter(p,'msg', true, @(x) islogical(x) || isnumeric(x));
addParameter(p,'RobustScale', true, @(x) islogical(x) || isnumeric(x));
addParameter(p,'SaveFigure', false, @(x) islogical(x) || isnumeric(x));
parse(p, City, varargin{:});
opts = p.Results;

City            = char(string(opts.City));
LastPeriod      = char(string(opts.LastPeriod));
doplot          = logical(opts.plots);
msg             = logical(opts.msg);
robustScale     = logical(opts.RobustScale);
saveFig         = logical(opts.SaveFigure);

%% Date range
endDate = datetime('today') - days(1);
switch LastPeriod
    case '1wk', startDate = endDate - calweeks(1);
    case '1mo', startDate = endDate - calmonths(1);
    case '3mo', startDate = endDate - calmonths(3);
    case '6mo', startDate = endDate - calmonths(6);
    case '1y',  startDate = endDate - calyears(1);
    case '2y',  startDate = endDate - calyears(2);
    case '5y',  startDate = endDate - calyears(5);
    case '10y', startDate = endDate - calyears(10);
    otherwise, error('Unsupported LastPeriod.');
end
startStr = datestr(startDate,'yyyy-mm-dd');
endStr   = datestr(endDate,'yyyy-mm-dd');

out = struct('City',City,'LastPeriod',LastPeriod,'TT',timetable(),'Indicators',struct(),'Success',false,'Message',"");

if msg, fprintf('\ngetWeather: %s (%s to %s)\n', City, startStr, endStr); end

%% Geocoding (Open-Meteo)
if msg, fprintf(' -> Geocoding... '); end
geo_url = sprintf('https://geocoding-api.open-meteo.com/v1/search?name=%s&count=1&language=en&format=json', urlencode(City));
try
    geo_data = webread(geo_url);
    if ~isfield(geo_data,'results') || isempty(geo_data.results)
        error('City not found.');
    end
    % Use the first result explicitly
    firstRes = geo_data.results(1);
    if ~isfield(firstRes,'latitude') || ~isfield(firstRes,'longitude')
        error('Geocoding returned unexpected format.');
    end
    Lat = firstRes.latitude; Lon = firstRes.longitude;
    if msg, fprintf('OK (Lat %.4f Lon %.4f)\n', Lat, Lon); end
catch ME
    out.Message = string(ME.message);
    error('Geocoding failed: %s', ME.message);
end

%% Download hourly surface variables from Open-Meteo
if msg, fprintf(' -> Downloading surface data... '); end
vars = 'temperature_2m,relative_humidity_2m,surface_pressure,wind_speed_10m,wind_gusts_10m,precipitation';
meteo_url = sprintf(['https://archive-api.open-meteo.com/v1/archive?' ...
    'latitude=%.6f&longitude=%.6f&start_date=%s&end_date=%s&hourly=%s'], Lat, Lon, startStr, endStr, vars);
try
    meteo_data = webread(meteo_url);
    if msg, fprintf('OK\n'); end
catch ME
    out.Message = string(ME.message);
    error('Data download failed: %s', ME.message);
end

%% Build timetable
if msg, fprintf(' -> Structuring & imputing... '); end
try
    Time = datetime(string(meteo_data.hourly.time(:)),'InputFormat','yyyy-MM-dd''T''HH:mm');
catch
    Time = datetime(meteo_data.hourly.time(:));
end

% Safe extractor: return column vector or NaNs if missing/empty
extractVarSafe = @(name) safeExtract(meteo_data, name, numel(Time));

Temp      = extractVarSafe('temperature_2m');
Humidity  = extractVarSafe('relative_humidity_2m');
Pressure  = extractVarSafe('surface_pressure');
WindSpeed = extractVarSafe('wind_speed_10m');
WindGusts = extractVarSafe('wind_gusts_10m');
Precip    = extractVarSafe('precipitation');

TT = timetable(Time, Temp, Humidity, Pressure, WindSpeed, WindGusts, Precip);

% Interpolate small gaps
varsNames = TT.Properties.VariableNames;
for i = 1:numel(varsNames)
    v = TT.(varsNames{i});
    if ~all(isnan(v))
        v = fillmissing(v,'linear');
        v = fillmissing(v,'nearest');
    end
    TT.(varsNames{i}) = v;
end
if msg, fprintf('Structuring done.\n'); end

%% Exponential Moving Averages (EMA) for Temperature
if msg, fprintf(' -> Computing Temperature EMAs... '); end
% We use movavg from Financial Toolbox if available, otherwise fallback to simple movmean
try
    emaFast = movavg(TT.Temp, 'exponential', 24);   % 24 hours fast trend
    emaSlow = movavg(TT.Temp, 'exponential', 24*7); % 7 days slow trend
catch
    % Fallback if Financial Toolbox is missing
    emaFast = movmean(TT.Temp, 24, 'omitnan');
    emaSlow = movmean(TT.Temp, 24*7, 'omitnan');
end
TT.TempEMAFast = emaFast;
TT.TempEMASlow = emaSlow;
if msg, fprintf('OK\n'); end

%% Robust Multivariate Outlier Detection (Anomalous Weather)
if msg, fprintf(' -> Computing robust multivariate anomalies... '); end
% Matrix of key meteorological variables
X = [TT.Temp, TT.Humidity, TT.Pressure, TT.WindGusts];

% If X is empty or all NaN, skip anomaly detection safely
if isempty(X) || all(all(isnan(X)))
    MD2 = nan(height(TT),1);
    isOutlier = false(height(TT),1);
    threshold = NaN;
    Sigma = NaN; Mu = NaN;
    medX = NaN; madX = NaN;
else
    if robustScale
        % median and Median Absolute Deviation (MAD) per variable (explicit)
        medX = median(X,1,'omitnan');
        madX = median(abs(X - medX),1,'omitnan');
        % Prevent zeros
        madX(madX==0) = 1;
        % scale (broadcast)
        Xs = (X - medX) ./ madX;
    else
        Xs = X;
        medX = mean(X,1,'omitnan');
        madX = std(X,0,1,'omitnan'); % sample std along columns
    end

    try
        % Use robustcov from Statistics and Machine Learning Toolbox if available
        [Sigma, Mu] = robustcov(Xs); 
        invSigma = pinv(Sigma);
        delta = Xs - Mu(:)'; 
        MD2 = sum((delta * invSigma) .* delta, 2);
    catch
        % Fallback to standard covariance
        C = cov(Xs,'omitrows'); Mu = mean(Xs,'omitnan'); invC = pinv(C);
        delta = Xs - Mu; MD2 = sum((delta * invC) .* delta, 2);
        Sigma = C;
    end

    % Flag hours above the 99th percentile of typical distances as "Anomalous"
    if all(isnan(MD2))
        threshold = NaN;
        isOutlier = false(size(MD2));
    else
        threshold = prctile(MD2(~isnan(MD2)), 99.0);
        isOutlier = MD2 > threshold;
    end
end

if msg, fprintf('OK (Found %d anomalous hours)\n', sum(isOutlier)); end

%% Fill out structure
out.TT = TT;
out.Indicators = struct('Mahalanobis',MD2,'IsOutlier',isOutlier,'Threshold',threshold,...
    'RobustScale',struct('Median',medX,'MAD',madX),'Cov',Sigma,'Mean',Mu);
out.Success = true;
out.Message = "OK";

%% Plotting (Dark Mode, Smooth Lines)
if doplot && height(TT)>0
    if msg, fprintf(' -> Plotting diagnostics (dark mode)... '); end
    x = TT.Time;

    % Create dark figure
    f = figure('Color',[0.06 0.06 0.06],'Name',['Weather Analysis: ' City],'InvertHardcopy','off');
    t = tiledlayout(3,1,'Padding','compact','TileSpacing','compact');

    % Common styling for dark theme
    bgColor      = get(f,'Color');           % dark
    axBgColor    = [0.08 0.08 0.08];         % slightly lighter than figure
    textColor    = [0.95 0.95 0.95];         % light text
    gridColor    = [0.35 0.35 0.35];         % subtle grid
    faintAlpha   = 0.25;                     % for faint raw traces
    lineWidthMain= 1.8;
    markerSize   = 6;

    % High-contrast palette (suitable for dark bg)
    C = [...
        0.9 0.9 0.9;   % raw temp (faint)
        0.0 0.7 1.0;   % EMA fast (cyan)
        1.0 0.55 0.0;  % EMA slow (orange)
        0.0 0.85 0.4;  % wind speed (green)
        1.0 0.2 0.2;   % wind gusts (red)
        0.2 0.6 1.0];  % precip (blue)

    % Smoothing kernels (simple moving average lengths in hours)
    smoothFast = 6;    % short smoothing for nicer hourly line
    smoothSlow = 24;   % for EMAs visualization

    % Fallback smoothing (handles short vectors)
    try
        rawTemp = TT.Temp;
        smoothRawTemp = movmean(rawTemp, min([numel(rawTemp), smoothFast]));
        smoothEMAfast = movmean(TT.TempEMAFast, min([numel(rawTemp), smoothSlow]));
        smoothEMAslow = movmean(TT.TempEMASlow, min([numel(rawTemp), smoothSlow*3]));
    catch
        smoothRawTemp = TT.Temp;
        smoothEMAfast = TT.TempEMAFast;
        smoothEMAslow = TT.TempEMASlow;
    end

    % PANEL 1: Temperature & EMAs
    ax1 = nexttile(1); hold(ax1,'on'); grid(ax1,'on');
    ax1.Color = axBgColor;
    ax1.XColor = textColor; ax1.YColor = textColor; ax1.GridColor = gridColor;
    ax1.GridAlpha = 0.6;
    ax1.Box = 'on';

    % faint raw trace for context
    hRaw = plot(ax1, x, smoothRawTemp, 'Color', [C(1,:) faintAlpha], 'LineWidth', 1, 'DisplayName','Hourly (smoothed)');
    % EMAs stronger
    hF = plot(ax1, x, smoothEMAfast, '-', 'Color', C(2,:), 'LineWidth', lineWidthMain, 'DisplayName','EMA (24h)');
    hS = plot(ax1, x, smoothEMAslow, '-', 'Color', C(3,:), 'LineWidth', lineWidthMain, 'DisplayName','EMA (7d)');

    ylabel(ax1,'Temperature (°C)','Color',textColor);
    title(ax1, sprintf('%s — Temperature (%s)', City, LastPeriod), 'Color', textColor, 'FontWeight','normal');
    legend(ax1, [hF hS], 'Location','best', 'TextColor', textColor, 'Color','none');

    % PANEL 2: Wind & Robust Anomalies
    ax2 = nexttile(2); hold(ax2,'on'); grid(ax2,'on');
    ax2.Color = axBgColor;
    ax2.XColor = textColor; ax2.YColor = textColor; ax2.GridColor = gridColor;
    ax2.GridAlpha = 0.6;
    ax2.Box = 'on';
    hWS = plot(ax2, x, TT.WindSpeed, '-', 'Color', C(4,:), 'LineWidth', lineWidthMain, 'DisplayName','Wind Speed');
    hWG = plot(ax2, x, TT.WindGusts, '-', 'Color', C(5,:), 'LineWidth', lineWidthMain, 'DisplayName','Wind Gusts');

    % --- Correlation and linear fit between Wind Speed and Gusts ---
    % Compute robust Pearson correlation and linear fit, ignoring NaNs
    ws = TT.WindSpeed;
    wg = TT.WindGusts;
    valid = ~isnan(ws) & ~isnan(wg);
    if any(valid)
        try
            R = corr(ws(valid), wg(valid), 'Type', 'Pearson', 'Rows', 'complete');
        catch
            % fallback if older MATLAB version: compute manually
            R = corrcoef(ws(valid), wg(valid));
            R = R(1,2);
        end

        % Linear fit (wg = a*ws + b) using only valid rows
        p = polyfit(ws(valid), wg(valid), 1);
        % Predicted gusts for every timestamp (NaNs preserved)
        predGust = nan(size(wg));
        predGust(valid) = polyval(p, ws(valid));

        % Plot the fitted gusts as a dashed line on the time axis
        hFit = plot(ax2, x, predGust, '--', 'Color', 0.85*[1 1 1], ...
            'LineWidth', 1.4, 'DisplayName', sprintf('Fit Gust=%.2f*Speed+%.2f', p(1), p(2)));

        % Annotate correlation and slope on the panel (upper-left)
        annStr = sprintf('r = %.2f, slope = %.2f', R, p(1));
        % Choose annotation location relative to axes
        xAnn = ax2.XLim(1) + 0.02*diff(ax2.XLim);
        yAnn = ax2.YLim(2) - 0.08*diff(ax2.YLim);
        text(ax2, xAnn, yAnn, annStr, 'Color', textColor, 'FontSize', 10, ...
            'BackgroundColor', axBgColor, 'EdgeColor', gridColor, 'Margin', 4);
    end

    % Mark anomalies with filled markers and halo
    if any(isOutlier)
        xi = x(isOutlier);
        yi = TT.WindGusts(isOutlier);
        % halo (larger faint marker behind)
        sHalo = scatter(ax2, xi, yi, markerSize*6, 'MarkerFaceColor', C(5,:), ...
            'MarkerEdgeColor', 'none', 'MarkerFaceAlpha', 0.18, 'HandleVisibility','off');

        sAnom = scatter(ax2, xi, yi, markerSize*1.6, 'MarkerFaceColor', C(5,:), ...
            'MarkerEdgeColor', [0.1 0.1 0.1], 'LineWidth', 0.6, 'DisplayName','Robust Anomaly');
    end

    ylabel(ax2,'Wind (units)','Color',textColor);
    legend(ax2, [hWS hWG], 'Location','northeast', 'TextColor', textColor, 'Color','none');

    % PANEL 3: Precipitation
    ax3 = nexttile(3); hold(ax3,'on'); grid(ax3,'on');
    ax3.Color = axBgColor;
    ax3.XColor = textColor; ax3.YColor = textColor; ax3.GridColor = gridColor;
    ax3.GridAlpha = 0.6;
    ax3.Box = 'on';
    % Use semi-transparent bars for dark bg
    b = bar(ax3, x, TT.Precip, 1, 'FaceColor', 'flat', 'EdgeColor', 'none');
    if ismatrix(b.CData)
        b.CData = repmat(C(6,:), size(b.CData,1), 1);
        b.FaceAlpha = 0.9;
    else
        b.FaceColor = C(6,:);
        b.FaceAlpha = 0.9;
    end
    ylabel(ax3,'Precipitation (mm)','Color',textColor);
    xlabel(ax3,'Time','Color',textColor);

    % Tidy up all axes: datetime tick color, font size
    axs = [ax1 ax2 ax3];
    for k = 1:numel(axs)
        axs(k).XColor = textColor;
        axs(k).YColor = textColor;
        axs(k).FontSize = 10;
        axs(k).TickDir = 'out';
        axs(k).XLim = [x(1) x(end)];
        % Improve datetime tick labels
        axs(k).XTickLabelRotation = 15;
    end

    linkaxes(axs,'x');

    % =========================================================================
    % APPLY CUSTOM DATATIPS IN FSDA STYLE
    % =========================================================================
    
    attachCustomDataTip(hRaw, TT, isOutlier);
    attachCustomDataTip(hF, TT, isOutlier);
    attachCustomDataTip(hS, TT, isOutlier);
    attachCustomDataTip(hWS, TT, isOutlier);
    attachCustomDataTip(hWG, TT, isOutlier);
    if exist('hFit', 'var')
        attachCustomDataTip(hFit, TT, isOutlier);
    end
    if any(isOutlier)
        attachCustomDataTip(sAnom, TT, isOutlier);
    end
    attachCustomDataTip(b, TT, isOutlier);
    
    % (Removed the old datacursormode UpdateFcn approach)

    drawnow;

    if saveFig
        fname = sprintf('FSDA_Meteo_%s_%s_dark.png', regexprep(City,'\s+','_'), LastPeriod);
        try
            exportgraphics(f,fname,'Resolution',300);
            if msg, fprintf(' -> Figure saved: %s\n', fname); end
        catch
            if msg, fprintf(' -> Failed to save figure.\n'); end
        end
    end
    if msg, fprintf('Done.\n'); end
end

end

%% Local helper: safe extraction of nested hourly field
function vec = safeExtract(meteo_data, name, nTime)
    % Return column vector of doubles of length nTime. If field missing or empty,
    % return NaN vector.
    try
        if isfield(meteo_data, 'hourly') && isfield(meteo_data.hourly, name) ...
                && ~isempty(meteo_data.hourly.(name))
            raw = meteo_data.hourly.(name);
            % Convert to double column vector, handle cell/char/string as needed
            vec = double(raw(:));
            if numel(vec) ~= nTime
                % If lengths differ, try to resize safely: pad with NaN or trim
                if numel(vec) < nTime
                    vec = [vec; nan(nTime - numel(vec), 1)];
                else
                    vec = vec(1:nTime);
                end
            end
        else
            vec = nan(nTime,1);
        end
    catch
        vec = nan(nTime,1);
    end
end

%% Helper Function in getYahoo style (DataTipTemplate)
function attachCustomDataTip(h, TT, isOutlier)
    % Prepare formatted strings for each row
    dateStr   = string(TT.Time, 'dd-MMM-yyyy HH:mm');
    tempStr   = compose('%.1f °C', TT.Temp);
    precipStr = compose('%.1f mm', TT.Precip);
    gustStr   = compose('%.1f km/h', TT.WindGusts);
    presStr   = compose('%.0f hPa', TT.Pressure);
    humStr    = compose('%.0f %%', TT.Humidity);
    
    % Create status column (Normal or Anomaly)
    statusStr = repmat("Normal", height(TT), 1);
    statusStr(isOutlier) = "ANOMALY (Robust MD)";
    
    % Replace the default datatip rows with our custom rows
    h.DataTipTemplate.DataTipRows = [ ...
        dataTipTextRow('Date', dateStr), ...
        dataTipTextRow('Status', statusStr), ...
        dataTipTextRow('Temp', tempStr), ...
        dataTipTextRow('Precip', precipStr), ...
        dataTipTextRow('Gusts', gustStr), ...
        dataTipTextRow('Pressure', presStr), ...
        dataTipTextRow('Humidity', humStr) ...
    ];
end
