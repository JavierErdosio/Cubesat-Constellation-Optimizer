# Results validation

| Script | Reference | Run time |
|:--|:--|:--|
| `python validation/validate_missions.py` | Real missions: Landsat, Oceansat and TRMM | seconds |
| `python validation/validate_stk.py` | 30 cases computed with STK in a published paper | about 5 minutes |
| `python validation/validate_gmat.py design contacts latitude50 --gmat <GMAT folder>` | GMAT R2026a, which must be installed | about 1 hour |

`validation/gmat` holds the scripts that `validate_gmat.py` generates; they can also be opened in GMAT.

## Reference

| Constellation | Sat. Count | Orb. plane count | Sat. separation | Periapsis altitude | Eccentricity |    Inclination    |    FOV    | Sensor type | Reference |
|:-------------:|:----------:|:----------------:|:---------------:|:------------------:|:------------:|:-----------------:|:---------:|:-----------:|:-----------:|
|    Landsat    |      2     |         1        |    180 [deg]    |      705 [km]      |       0      |     98.2 [deg]    |  15 [deg] |   Passive   |[eoportal](https://www.eoportal.org/satellite-missions/landsat-9) |
|    Oceansat   |      1     |         1        |        -        |      720 [km]      |       0      |     98.2 [deg]    |  90 [deg] |   Passive   |[eoportal](https://www.eoportal.org/satellite-missions/oceansat-3) |
|      TRMM     |      1     |         1        |        -        |      403 [km]      |       0      |      35 [deg]     |  95 [deg] |   Active    |[eoportal](https://www.eoportal.org/satellite-missions/trmm) & [NASA Presentation](https://gpm.nasa.gov/sites/default/files/meeting_files/2021_IPWG_Workshop/PMM.ACCP_.pdf)|
## Results
Taking into consideration Puerto Rico's territory (following `territories/puerto_rico.geojson`):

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

`territories/puerto_rico.geojson` holds the polygon above. Run `python validation/validate_missions.py`
(defaults: secular J2, swept swath, 30 s step, epoch 2026-03-20 12:00 UTC, three durations of
20, 25 and 30 times the expected revisit time):

| Constellation | Expected mean revisit time | Simulated mean revisit time |  Error  |
|:-------------:|:--------------------------:|:---------------------------:|:-------:|
|    Landsat    |     192 hours              |        191.99 hours         |  0.00 % |
|    Oceansat   |      48 hours              |         47.95 hours         | -0.11 % |
|      TRMM     |   $\approx$ 11.5 hours     |         10.79 hours         | -6.18 % |

Notes:
* Landsat flies the WRS-2 grid (233 revolutions every 16 days). With J2 that repeat cycle is
  closed at 699.6 km in this model, which `validate_missions.py` uses instead of the nominal 705 km;
  at 705 km the ground track drifts and the error becomes -15 %.
* Sun-synchronous missions are placed at their real node local time (Landsat 10:00 and
  Oceansat-3 12:00 descending node) with `ephemeris.raan_for_ltan`.
* A single small territory is sensitive to where the ground tracks fall relative to it, i.e. to
  the epoch. Over six dates spread through 2026, starting at 12:00 UTC, the errors range from -2.6 to 0.0 % (Landsat),
  -4.4 to -0.1 % (Oceansat) and -6.2 to +12.2 % (TRMM), with medians of 0.0, -0.1 and -1.8 %.
  The start time matters too: from 2026-11-30 09:00 UTC, Oceansat gives 24 h (-50 %), because the territory falls
  within the swath on two consecutive days.
* `python validation/validate_missions.py --no-j2 --swath snapshot` runs the thesis model (two-body motion,
  instantaneous footprint) with the corrected footprint geometry.

## Comparison with STK

Crisp, Livadiotti and Roberts publish maximum revisit times computed with STK in *A Semi-Analytical
Method for Calculating Revisit Time for Satellite Constellations with Discontinuous Coverage*
([arXiv:1807.02021](https://arxiv.org/abs/1807.02021)). Their 30 cases use circular orbits with J2, a minimum
elevation angle, no lighting constraint and 60 days of simulation. `python validation/validate_stk.py` reproduces them:

| Cases | Count | Within 0.1 % of STK | Largest error among them |
|:--|--:|--:|--:|
| Table 1: altitude, inclination and elevation angle, at the equator | 10 | 10 | 0.06 % |
| Table 2: sun-synchronous orbit at 500 km, latitudes from 0 to 80 deg | 17 | 16 | 0.07 % |
| Table 3: Walker constellations of 3 satellites | 3 | 3 | 0.07 % |

The exception is latitude 50 deg: the simulator gives 38.19 h and the paper 25.23 h. GMAT R2026a, run for the
same orbit and 72 ground stations along that parallel, also gives a maximum of 38.19 h: 12 stations have that gap
and the other 60 have 25.23 h or less. The published value is therefore probably missing the longitudes with the longest gap.

## Comparison with GMAT

A 25-satellite design (5 planes of 5 satellites, 1100 x 1436 km, e = 0.022, i = 88.5 deg, argument of periapsis
90 deg, phasing arc of 355 deg) was propagated for 30 days from 2026-05-21 12:00 UTC with GMAT R2026a. This covers
what the STK cases do not: eccentric orbits, several satellites per plane, a narrow sensor (FOV of 20.6 deg), the
lighting constraint and the mean wait. The coverage of the GMAT orbits over mainland Argentina (40 km grid) was computed with
separate code: the true sensor cone intersected with the WGS84 ellipsoid, and the Sun position given by GMAT.

| Orbits | Coverage geometry | Coverage | Mean revisit | Mean wait | Maximum revisit |
|:--|:--|--:|--:|--:|--:|
| Simulator (secular J2) | Simulator | 100 % | 7.34 h | 7.56 h | 24.05 h |
| Simulator (secular J2) | Independent | 100 % | 7.29 h | 7.53 h | 24.04 h |
| GMAT, J2 only | Independent | 100 % | 7.26 h | 7.53 h | 24.04 h |
| GMAT, full model | Independent | 100 % | 7.26 h | 7.53 h | 24.04 h |

The full model includes 20x20 gravity, Sun and Moon, solar radiation pressure and drag for a 10 kg, 0.06 m2 satellite.

* After 30 days the sub-satellite points differ by 157 km at most with J2 only and by 288 km with the full model
  (medians of 70 and 160 km), mostly along the track, i.e. less than a minute of delay or advance. Statistics barely change,
  but the value of an individual point can: 5 % of the points change their maximum revisit time by more than 2 h.
* GMAT's own contact locator finds 1942 passes above 77.4 deg of elevation over six Argentine cities, and the
  simulator orbits also give 1942. 1932 of them match, with a median difference of 4 to 5 s.
* The comparison revealed that the Sun direction was referred to J2000 instead of the equinox of date, a constant
  0.38 deg offset (1.6 min in the lighting). It is corrected and now agrees with GMAT within 0.005 deg.
* It covers one design and one month. Launch and deployment errors, station keeping and cloud cover are not modelled.
