# Results validation
## Reference

| Constellation | Sat. Count | Orb. plane count | Sat. separation | Periapsis altitude | Eccentricity |    Inclination    |    FOV    | Sensor type | Reference |
|:-------------:|:----------:|:----------------:|:---------------:|:------------------:|:------------:|:-----------------:|:---------:|:-----------:|:-----------:|
|    Landsat    |      2     |         1        |    180 [deg]    |      705 [km]      |       0      |     98.2 [deg]    |  15 [deg] |   Passive   |[eoportal](https://www.eoportal.org/satellite-missions/landsat-9) |
|    Oceansat   |      1     |         1        |        -        |      720 [km]      |       0      |     98.2 [deg]    |  90 [deg] |   Passive   |[eoportal](https://www.eoportal.org/satellite-missions/oceansat-3) |
|      TRMM     |      1     |         1        |        -        |      403 [km]      |       0      |      35 [deg]     |  95 [deg] |   Active    |[eoportal](https://www.eoportal.org/satellite-missions/trmm) & [NASA Presentation](https://gpm.nasa.gov/sites/default/files/meeting_files/2021_IPWG_Workshop/PMM.ACCP_.pdf)|
## Results
Taking into consideration Puerto Rico's territory (following ` territory.geojson `):

```
{
  "type": "FeatureCollection",
  "features": [
    {
      "type": "Feature",
      "properties": {},
      "geometry": {
        "coordinates": [
          [
            [
              -67.36054702427634,
              18.603248124257206
            ],
            [
              -67.36054702427634,
              17.77172773786721
            ],
            [
              -65.52783907545542,
              17.77172773786721
            ],
            [
              -65.52783907545542,
              18.603248124257206
            ],
            [
              -67.36054702427634,
              18.603248124257206
            ]
          ]
        ],
        "type": "Polygon"
      }
    }
  ]
}


```

After running the 3 simulations of each constellation, the following average results were obtained with the original simulator (two-body, instantaneous footprint):

| Constellation | Expected mean revisit time | Simulated mean revisit time |  Error  |
|:-------------:|:--------------------------:|:---------------------------:|:-------:|
|    Landsat    |     8 days (192 hours)     |   7.77 days (186.58 hours)  | -2.82 % |
|    Oceansat   |      2 days (48 hours)     |   1.996 days (47.90 hours)  | -0.21 % |
|      TRMM     |     $\approx$ 11.5 hours   |         11.23 hours         | -2.32 % |

## Results with the refactored simulator

`territories/puerto_rico.geojson` holds the polygon above. Run `python validation.py`
(defaults: secular J2, swept swath, 30 s step, epoch 2026-03-20 12:00 UTC, three durations of
20, 25 and 30 times the expected revisit time):

| Constellation | Expected mean revisit time | Simulated mean revisit time |  Error  |
|:-------------:|:--------------------------:|:---------------------------:|:-------:|
|    Landsat    |     192 hours              |        188.39 hours         | -1.88 % |
|    Oceansat   |      48 hours              |         47.95 hours         | -0.11 % |
|      TRMM     |   $pprox$ 11.5 hours     |         10.79 hours         | -6.18 % |

Notes:
* Landsat flies the WRS-2 grid (233 revolutions every 16 days). With J2 that repeat cycle is
  closed at 699.6 km in this model, which `validation.py` uses instead of the nominal 705 km;
  at 705 km the ground track drifts and the error becomes -16 %.
* Sun-synchronous missions are placed at their real node local time (Landsat 10:00 and
  Oceansat-3 12:00 descending node) with `ephemeris.raan_for_ltan`.
* A single small territory is sensitive to where the ground tracks fall relative to it, i.e. to
  the epoch. Over six epochs spread through 2026 the median errors are -0.9 % (Landsat),
  -0.1 % (Oceansat) and -1.6 % (TRMM).
* `python validation.py --no-j2 --swath snapshot` runs the thesis model (two-body motion,
  instantaneous footprint) with the corrected footprint geometry.
