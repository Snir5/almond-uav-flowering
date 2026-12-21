"""Seasonal agro-climatic indicators from the orchard weather station (paper 2.3.3 and 2.8.4, Table S7).

For each season, 10-min station records from 1 November of the previous year to the end of the flight day are
resampled to hourly values and summarised: Chill Portions (Dynamic Model, Fishman et al., 1987), late chill (Jan-Feb),
Chill Hours (<= 7 C), GDD (base 4.5 C) for February and January-February, February mean diurnal temperature range,
radiation, rain, heat-stress, dry, windy and frost hours.
Input: config.STATION_DIR/<season>.csv (station export with Hebrew column headers, not distributed).
Output: OUTPUT_ROOT/climate/climate_seasonal_station.csv (one row per season; the distributed equivalent is
data/climate_seasonal.csv). The 15 Oct to 28 Feb chill-model values are computed in dormancy_models_from_climate.py.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2])); import config
import pandas as pd
import numpy as np
import os

# ==========================================
# CONFIGURATION
# ==========================================
# Flight date of each season (YYYY-MM-DD); features run from 1 November of the previous year to this date.
FLIGHT_DATES = {
    2021: "2021-03-07",
    2022: "2022-03-02",
    2023: "2023-03-01",
    2024: "2024-02-29"
}

CLIMATE_DIR = str(config.STATION_DIR)

# Station export headers -> English names. The station exports its column headers in Hebrew; they are written
# here as Unicode escapes (same strings) so that the source file is ASCII. In order: station, date and time (UTC),
# date and time (summer time), global radiation (W/m2), relative humidity (%), temperature (C), maximum temperature
# (C), minimum temperature (C), rainfall (mm), wind speed (m/s).
COLUMN_TRANSLATION = {
    '\u05ea\u05d7\u05e0\u05d4': 'Station',
    '\u05ea\u05d0\u05e8\u05d9\u05da \u05d5\u05e9\u05e2\u05d4 (\u05e9\u05e2\u05d5\u05df \u05e2\u05d5\u05dc\u05de\u05d9)': 'Datetime',   # UTC variant
    '\u05ea\u05d0\u05e8\u05d9\u05da \u05d5\u05e9\u05e2\u05d4 (\u05e9\u05e2\u05d5\u05df \u05e7\u05d9\u05e5)': 'Datetime',      # DST/summer-time variant
    '\u05e7\u05e8\u05d9\u05e0\u05d4 \u05d2\u05dc\u05d5\u05d1\u05dc\u05d9\u05ea (\u05d5\u05d5\u05d0\u05d8/\u05de"\u05e8)': 'Global_Radiation',
    '\u05dc\u05d7\u05d5\u05ea \u05d9\u05d7\u05e1\u05d9\u05ea (%)': 'Relative_Humidity',
    '\u05d8\u05de\u05e4\u05e8\u05d8\u05d5\u05e8\u05d4 (C\u00b0)': 'Temperature',
    '\u05d8\u05de\u05e4\u05e8\u05d8\u05d5\u05e8\u05ea \u05de\u05e7\u05e1\u05d9\u05de\u05d5\u05dd (C\u00b0)': 'Max_Temperature',
    '\u05d8\u05de\u05e4\u05e8\u05d8\u05d5\u05e8\u05ea \u05de\u05d9\u05e0\u05d9\u05de\u05d5\u05dd (C\u00b0)': 'Min_Temperature',
    '\u05db\u05de\u05d5\u05ea \u05d2\u05e9\u05dd (\u05de"\u05de)': 'Rainfall',
    '\u05de\u05d4\u05d9\u05e8\u05d5\u05ea \u05e8\u05d5\u05d7 (\u05de\u05d8\u05e8 \u05dc\u05e9\u05e0\u05d9\u05d4)': 'Wind_Speed'
}

# ==========================================
# CORE FUNCTIONS
# ==========================================
def calculate_dynamic_chilling_portions(hourly_temps):
    """Implements the Dynamic Model state machine (Fishman et al., 1987)."""
    A_0, A_1 = 139500, 2.567e18
    E_0, E_1 = 4153.5, 12888.8
    inter_stage_value = 0.0
    portions = 0.0
    
    for T_c in hourly_temps:
        T_k = T_c + 273.15
        k_0 = A_0 * np.exp(-E_0 / T_k)
        k_1 = A_1 * np.exp(-E_1 / T_k)
        
        if k_1 != 0:
            inter_stage_value = inter_stage_value * np.exp(-k_1) + (k_0 / k_1) * (1.0 - np.exp(-k_1))
        else:
            inter_stage_value += k_0
            
        if inter_stage_value >= 1.0:
            portions += 1.0
            inter_stage_value -= 1.0
            
    return portions

def process_climate_year(target_year, end_date_str, df_master):
    """Agro-climatic features from 1 November to the flight date; written as <feature>_<year> columns of df_master."""
    print(f"\n--- Processing Year: {target_year} | Cut-off Date: {end_date_str} ---")
    
    weather_file = os.path.join(CLIMATE_DIR, f"{target_year}.csv")
    if not os.path.exists(weather_file):
        print(f"Warning: Data for {target_year} not found. Skipping.")
        return df_master

    start_date_str = f"{target_year - 1}-11-01"

    # 1. Load & Filter (Strictly up to the flight date)
    df_raw = pd.read_csv(weather_file).rename(columns=COLUMN_TRANSLATION)
    if 'Datetime' not in df_raw.columns:
        raise ValueError(f"Datetime column not found. Actual columns: {df_raw.columns.tolist()}")
    df_raw['Datetime'] = pd.to_datetime(df_raw['Datetime'], dayfirst=True)
    
    # keep records up to the end of the flight day (23:59:59)
    end_date_filter = pd.to_datetime(end_date_str) + pd.Timedelta(days=1) - pd.Timedelta(seconds=1)
    df_filtered = df_raw[(df_raw['Datetime'] >= start_date_str) & (df_raw['Datetime'] <= end_date_filter)].copy()

    numeric_columns = ['Temperature', 'Max_Temperature', 'Min_Temperature', 'Relative_Humidity', 'Global_Radiation', 'Rainfall', 'Wind_Speed']
    for col in numeric_columns:
        if col in df_filtered.columns:
            df_filtered[col] = pd.to_numeric(df_filtered[col], errors='coerce')

    # 2. Resampling (10-min to Hourly)
    df_filtered.set_index('Datetime', inplace=True)
    agg_rules = {'Temperature': 'mean'}
    # Dedicated max/min columns may not exist in all CSV exports — fall back
    # to deriving daily max/min from hourly Temperature if they're absent.
    if 'Max_Temperature' in df_filtered.columns: agg_rules['Max_Temperature'] = 'max'
    if 'Min_Temperature' in df_filtered.columns: agg_rules['Min_Temperature'] = 'min'
    if 'Relative_Humidity' in df_filtered.columns: agg_rules['Relative_Humidity'] = 'mean'
    if 'Global_Radiation' in df_filtered.columns: agg_rules['Global_Radiation'] = 'mean'
    if 'Rainfall' in df_filtered.columns: agg_rules['Rainfall'] = 'sum'
    if 'Wind_Speed' in df_filtered.columns: agg_rules['Wind_Speed'] = 'mean'

    df_hourly = df_filtered.resample('1h').agg(agg_rules).dropna(subset=['Temperature']).reset_index()
    df_hourly['Date'] = df_hourly['Datetime'].dt.date
    df_hourly['Month'] = df_hourly['Datetime'].dt.month

    # 3. Calculate Features
    hourly_temps = df_hourly['Temperature'].to_numpy()
    chill_portions = calculate_dynamic_chilling_portions(hourly_temps)
    chill_hours_simple = np.sum(hourly_temps <= 7.0)
    
    df_jan_feb_hourly = df_hourly[df_hourly['Month'].isin([1, 2])]
    late_chill_portions = calculate_dynamic_chilling_portions(df_jan_feb_hourly['Temperature'].to_numpy()) if not df_jan_feb_hourly.empty else 0

    # GDD Calculation
    # Use dedicated Max/Min columns if available; otherwise derive from hourly Temperature.
    daily_agg = df_hourly.groupby('Date')
    if 'Max_Temperature' in df_hourly.columns and 'Min_Temperature' in df_hourly.columns:
        daily_stats = daily_agg.agg(
            Daily_Max=('Max_Temperature', 'max'),
            Daily_Min=('Min_Temperature', 'min'),
            Month=('Month', 'first')
        ).reset_index()
    else:
        daily_stats = daily_agg.agg(
            Daily_Max=('Temperature', 'max'),
            Daily_Min=('Temperature', 'min'),
            Month=('Month', 'first')
        ).reset_index()
    
    daily_stats['GDD_Base'] = ((daily_stats['Daily_Max'] + daily_stats['Daily_Min']) / 2) - 4.5
    daily_stats['GDD_Base'] = np.clip(daily_stats['GDD_Base'], 0, None)
    daily_stats['DTR'] = daily_stats['Daily_Max'] - daily_stats['Daily_Min']

    gdd_feb_only = daily_stats[daily_stats['Month'] == 2]['GDD_Base'].sum()
    gdd_jan_feb = daily_stats[daily_stats['Month'].isin([1, 2])]['GDD_Base'].sum()
    avg_dtr_feb = daily_stats[daily_stats['Month'] == 2]['DTR'].mean()

    df_feb_hourly = df_hourly[df_hourly['Month'] == 2]
    cumulative_radiation_feb = (df_feb_hourly['Global_Radiation'].sum() * 3600) / 1e6 if 'Global_Radiation' in df_feb_hourly.columns else 0
    
    is_dry = df_feb_hourly['Relative_Humidity'] < 35.0
    max_consecutive_dry_hours = is_dry.groupby((~is_dry).cumsum()).sum().max() if not is_dry.empty else 0

    transition_ratio = chill_portions / gdd_feb_only if gdd_feb_only > 0 else 0
    frost_hours = np.sum(hourly_temps <= 0.0)
    heat_stress_hours_feb = np.sum(df_feb_hourly['Temperature'] > 25.0) if not df_feb_hourly.empty else 0
    
    total_rain_feb = df_feb_hourly['Rainfall'].sum() if 'Rainfall' in df_feb_hourly.columns else 0
    high_wind_hours_feb = np.sum(df_feb_hourly['Wind_Speed'] > 5.0) if 'Wind_Speed' in df_feb_hourly.columns else 0

    print(f" -> Chill Portions: {chill_portions:.2f} | Late Chill: {late_chill_portions:.2f} | GDD Feb: {gdd_feb_only:.2f}")

    # 4. Data Injection
    df_master[f"Chill_Portions_{target_year}"] = round(chill_portions, 2)
    df_master[f"Late_Chill_{target_year}"] = round(late_chill_portions, 2)
    df_master[f"Chill_Hrs_{target_year}"] = int(chill_hours_simple)
    df_master[f"GDD_Feb_{target_year}"] = round(gdd_feb_only, 2)
    df_master[f"GDD_Jan_Feb_{target_year}"] = round(gdd_jan_feb, 2)
    df_master[f"Avg_DTR_Feb_{target_year}"] = round(avg_dtr_feb, 2)
    df_master[f"Rad_Feb_{target_year}"] = round(cumulative_radiation_feb, 2)
    df_master[f"Max_Dry_Hrs_{target_year}"] = int(max_consecutive_dry_hours)
    df_master[f"Trans_Ratio_{target_year}"] = round(transition_ratio, 3)
    df_master[f"Frost_Hrs_{target_year}"] = int(frost_hours)
    df_master[f"Heat_Stress_Feb_{target_year}"] = int(heat_stress_hours_feb)
    df_master[f"Rain_Feb_{target_year}"] = round(total_rain_feb, 1)
    df_master[f"High_Wind_Hrs_{target_year}"] = int(high_wind_hours_feb)

    return df_master

# ==========================================
# MAIN
# ==========================================
if __name__ == "__main__":
    rows = []
    for target_year, flight_date in FLIGHT_DATES.items():
        one = process_climate_year(target_year, flight_date, pd.DataFrame(index=[0]))
        sfx = f"_{target_year}"
        rec = {"season": target_year}
        rec.update({c[:-len(sfx)]: one.at[0, c] for c in one.columns if c.endswith(sfx)})
        rows.append(rec)
    out = config.out_dir("climate") / "climate_seasonal_station.csv"
    pd.DataFrame(rows).to_csv(out, index=False)
    print("written", out)
