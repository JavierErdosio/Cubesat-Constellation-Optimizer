<h1 style="text-align: center;">Final Project - Engineering Degree</h1>

<h2 style="text-align: center;">Análisis y Optimización de Puntos de Lanzamiento para una Constelación Académica de CubeSats: Caso Nano 70/30</h2>

## Overview

This project focuses on the simulation and analysis of a CubeSat constellation designed to provide coverage over Argentina.

The simulated satellites are equipped with a **multispectral imaging payload**, enabling potential applications such as environmental monitoring, agriculture, and disaster management.

## Table of contents
1) [Current Status](#current-status-as-of-december-17-2026)
2) [Roadmap / Future Work](#roadmap--future-work)
3) [How to use](#how-to-use)
4) [Project structure](#project-structure)
5) [Documentation](#documentation)
6) [Notes](#notes)


## Current Status (as of December 17 2026)


The project currently includes:

* Coverage and revisit time statistics over any territory, with heatmaps (secular J2, real Sun position)
* Ground track generation
* 3D orbital visualization (video output)
* Automatic constellation optimization with coverage and maximum gap limits
* Validation against real missions, STK and GMAT

These features allow for the analysis of satellite coverage and orbital behavior.


### Ground Track Visualization

Generates the satellite ground track over Earth's surface:

![Ground Track](/assets/GroundTrack.png)



### 3D Orbit Visualization

Interactive 3D visualization built using `pyvista`, exported as a video:

![3D Orbit Visualization](assets/satelite.gif)

### Optuna optimization
Use of Optuna Library to minimize the mean wait for the next observation and creation of database with MySQL in order to display results with Optuna Dashboard 

![Optuna screenshot](assets/optuna.png)

## Roadmap / Future Work

Planned improvements include:


* Maneuver planning

  * Parking to final orbit

* Launch simulation

  * Modeling of launches
  * Use of optuna to generate database for launch selection

## How to use
1) Install dependencies:

  ```
  pip install -r requirements.txt
  ```

2) Provide the region of interest as a WGS84 polygon named `territory.geojson`, or point `TERRITORY_FILE` to one of the examples in `territories/`.
3) The scripts ship with example values: edit the configuration block at the top of `main.py` (single constellation) or `optimization.py` (sensor, limits, epochs) and the search ranges in `objective`. For Argentina, use `EPSG = 5343`.
4) Run `python main.py` to obtain revisit statistics, heatmaps, the ground track and a 3D animation
   (`python main.py --no-plots` skips the interactive windows).
5) Set the Optuna storage and run `python optimization.py` to minimise the mean wait for the next observation:

  ```
  $env:OPTUNA_STORAGE = "mysql+pymysql://user:password@localhost:3306/optuna_db"   # PowerShell
  export OPTUNA_STORAGE="mysql+pymysql://user:password@localhost:3306/optuna_db"   # bash
  ```

6) `python -m pytest tests` runs the unit tests. The validation scripts are described in [validation/ResultValidation.md](./validation/ResultValidation.md).

### MySQL and Optuna dashboard

If you don't have a MySQL server nor an Optuna dashboard server, both can be created using docker. Modify for your application:
```
sudo docker run --name optuna-mysql -e MYSQL_ROOT_PASSWORD=password -e MYSQL_DATABASE=optuna_db -p 3306:3306 -d mysql:latest
```

After having a MySQL server running, run `optimization.py` with `OPTUNA_STORAGE` pointing to it to generate the optuna database. If this step isn't done, the following command will give a database version error.

```
sudo docker run -it --name optuna-dashboard -d --rm -p 8080:8080 ghcr.io/optuna/optuna-dashboard mysql+pymysql://root:password@localhost:3306/optuna_db
```

Optuna dashboard will be available at [http://localhost:8080](http://localhost:8080).

## Project structure

| File | Content |
|:--|:--|
| `constellation.py` | Constellation definition (planes, phasing) and orbital elements |
| `propagation.py` | Analytic Kepler propagation, optional secular J2, ECI to ECEF, latitude/longitude |
| `ephemeris.py` | Epoch, Greenwich sidereal time and Sun direction (astropy) |
| `coverage.py` | Territory grid, swath geometry, revisit statistics and heatmaps |
| `simulation.py` | Simulation settings and the coverage pipeline shared by every script |
| `ground_track.py` / `orbit_animation.py` | 2D ground track (matplotlib) and 3D animation (pyvista) |
| `main.py` / `optimization.py` | Entry points |
| `validation/` | Comparison with real missions, published STK results and GMAT: scripts and results |
| `territories/` | Example territories (mainland Argentina, Puerto Rico) |
| `tests/` | Unit tests (pytest) |

## Documentation
- [Results validation](./validation/ResultValidation.md)

## Notes

This is an academic project and is actively under development.