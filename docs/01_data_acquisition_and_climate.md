# Stage 1. Data acquisition, field references and climate (paper 2.2, 2.3, 2.7, Table 1, Table 4, Table S7)

## What was collected

| Season | Flight date | Sensor | Mosaic images | Geotagging |
|---|---|---|---|---|
| 2021 | 7 March 2021 (DOY 66) | Sony ILCE-6000 | 172 | recovered from photogrammetric camera positions (no EXIF GNSS) |
| 2022 | 2 March 2022 (DOY 61) | Canon EOS 6D | 115 | native EXIF |
| 2023 | 1 March 2023 (DOY 60) | DJI Zenmuse L1 (RGB) | 386 | native EXIF |
| 2024 | 29 February 2024 (DOY 60) | DJI Zenmuse H20T (RGB) | 659 | native EXIF |

One flight per season, about 50 m above ground; 1,332 source images in the four mosaics. The study plot is rows 39
to 76 of a commercial block near Kedma (6.4 ha polygon), 1,363 trees: UEF 909, cultivar 53 215, cultivar 54 239,
spacing 6 m x 7 m, six-row pattern 54-UEF-UEF-53-UEF-UEF.

Field references (not distributed, available on request):
- planting-row cultivar records and five surveyed control points (cultivar assignment, Stage 4);
- RTK-GNSS positions of 162 trees (positional accuracy, Stage 3);
- 2021 tree-level phenology survey, 20 trees on 3 Feb, 15 Feb and 7 Mar 2021;
- growers' bud-and-bloom survey 2022 to 2024 (0 to 10 photographic scale);
- 10-min records of the Hafetz Haim station (about 9 km north), from 15 October of the preceding year.

## Climate indicators

Script: `src/climate_phenology/climate_feature_extractor.py` (station 10-min records -> hourly -> seasonal values),
`src/climate_phenology/chill_models_and_t50.py` (three chilling models, 15 Oct to 28 Feb).

| Indicator | Definition in code | Period |
|---|---|---|
| Chill Portions | Dynamic Model (Fishman et al., 1987), hourly, standard constants (E0 4153.5, E1 12888.8, A0 139500, A1 2.567e18, slope 1.6, Tf 277) | 1 Nov to flight day; and 15 Oct to 28 Feb |
| Late chill | Chill Portions of January and February hours only | Jan to Feb |
| GDD | daily (max + min)/2 - 4.5 C, clipped at 0, summed | Feb; Jan to Feb |
| Chill Hours | hours with 0 <= T <= 7.2 C | 15 Oct to 28 Feb |
| Utah Chill Units | Richardson et al. (1974) weights (Table 4) | 15 Oct to 28 Feb |
| DTR, heat, rain, dry, wind | February mean daily range; hours > 25 C; rain sum; longest run RH < 35%; hours wind > 5 m/s | Feb |

![climate](figures/climate_seasonal.png)

Validation: rerunning the extractor on the station files reproduces every value of `data/climate_seasonal.csv`
exactly; `chill_models_and_t50.py` reproduces CP 18.0 / 35.7 / 25.9 / 16.1, Chill Hours 93 / 169 / 136 / 10 and Utah
-1,009 / -417 / -708.5 / -1,136.5 (Table S7).

Note for readers: two chilling windows are reported. The 1 November to flight-day window (18, 35, 25, 10 CP) is the
primary seasonal indicator (Table 4, Fig. 9a); the common 15 October to 28 February window (18.0, 35.7, 25.9, 16.1 CP)
is used only for the comparison of the three chilling models (Section 3.5). The 2024 values differ most (10 vs 16.1 CP)
because the windows differ in start and end date.
