This function, getWeather, downloads hourly historical meteorological data for a named city from the Open‑Meteo API, organizes the data into a MATLAB timetable, computes smoothed temperature trends (EMAs), detects robust multivariate anomalies (Mahalanobis‑style distances), and produces a dark themed diagnostic figure with custom datatips and an optional saved PNG. It’s designed as a small, self‑contained analysis pipeline for exploratory weather/meteorological quality checks.

What It Does (Step‑by‑step)
Input parsing: accepts a city name and optional Name=Value arguments:
LastPeriod (e.g., '1wk','1mo',…); plots (logical); msg (console output); RobustScale (use MAD scaling); SaveFigure.
Geocoding: looks up latitude/longitude via Open‑Meteo geocoding API and validates the response.
Data download: requests hourly archive variables (temperature, humidity, pressure, wind speed/gusts, precipitation) for the requested date range.
Timetable construction: converts server timestamps to MATLAB datetimes and places all variables into a tidy timetable. Small gaps are linearly interpolated (then nearest) to produce continuous series for plotting/analysis.
Temperature smoothing: computes exponential moving averages (EMAs). If the Financial Toolbox movavg is unavailable, it falls back to movmean with appropriate windows.
Robust anomaly detection: builds a multivariate matrix [Temp, Humidity, Pressure, WindGusts], optionally scales by median/MAD, then computes a robust covariance (robustcov when available) and Mahalanobis distances. Hours above the 99th percentile are flagged as anomalies.
Plotting: creates a three‑panel dark figure (temperature+EMAs; wind speed/gusts with anomalies and a fitted Gust vs Speed regression; precipitation bars). Custom DataTipTemplate rows present formatted date, anomaly status, and key variable values. Optionally exports a PNG.
Why It’s Useful
Rapid, repeatable workflow: one function gives end‑to‑end retrieval → cleaning → visualization → anomaly detection.
Robust anomaly detection: MAD scaling + robustcov reduce sensitivity to outlying values and non‑Gaussian distributions common in weather variables.
Practical diagnostics: EMAs, fitted gust vs. speed line, and highlighted anomalous hours help spot instrument errors, microburst events, storms, or unexpected sensor behavior.
Usable output: returns a timetable (easy to subset, aggregate, or export) and an Indicators struct for automated monitoring, alerting, or downstream modeling.
Extensible: easy to add more variables, different detection thresholds, rolling correlation analyses, or timezone conversion.
Typical Use Cases
Operational quality control for a local meteorological station or ingest pipeline.
Exploratory analysis before building forecasting or nowcasting models.
Identifying stormy periods (large gusts relative to wind speed) or sensor malfunctions.
Quick monitoring/reporting with saved diagnostic figures.
Limitations & Things To Watch
Timezone: Open‑Meteo archive returns UTC; convert to local time if required.
Units: Open‑Meteo wind units are typically m/s—datatip labels show km/h in places; verify/adjust unit conversions.
API reliability & rate limits: network or API changes can break webread calls; consider caching or retry logic for production use.
Small samples: robust covariance requires enough observations; fallback uses pinv, but results can be noisy with very short periods.
