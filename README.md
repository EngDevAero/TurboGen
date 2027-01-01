# TurboGen

A Turbomachinery design tool that generates the full component in 3D. The geometry
can be displayed as a single passage or as the full component.

## Features

### Impeller

- **Meridional profile:** Hub and shroud inlet/outlet points.
- **Blade aerofoil profile:** Constant blade angle (beta), thickness distribution, and number of blades.
- **LE and TE trimming:** Adjust the elliptical tips by setting the number of points it will take effect from the edge.

### Plots
- Meridional profile with streamlines and inlet/outlet normals.
- Beta distribution and camber in the streamwise direction.
- 2D blade profile at a chosen span fraction.

![Meridional profile](docs/assets/meridional_profile.png)
![Blade's angle distributions](docs/assets/angle_distributions_at_05.png)
![Blade thickness distribution](docs/assets/blade_thickness_distribution_at_05.png)
![Blade profile](docs/assets/blade_profile_at_05.png)

### 3D components
- Single passage, Full impeller

![Periodic passage](docs/assets/periodic_passage.png)
![Full impeller](docs/assets/full_impeller.png)

### Export
- Export the 3D geometry as `.step`, compatible with CAD tools.

## Quick Start

### 1. Clone the repository
```sh
git clone https://github.com/EngDevAero/TurboGen.git
```

### 2. Install & Run

With `uv` (recommended):
```sh
uv sync
uv run turbogen -c examples/impeller_with_splitters/ --plot-all --single-pass --full-impeller --edges --preview
```

With `pip`:
```sh
python -m venv .venv
source .venv/bin/activate
turbogen -c examples/impeller_with_splitters/ --plot-all --single-pass --full-impeller --edges --preview
```

## Configuration

### File structure

```
CASE_DIR/
├── design_constraints.json
├── blade_span_frac.json
└── splitter_blades
    └── splitter1.json
```

### `design_constraints.json`
Defines the global geometry, resolution, and blade layout settings for the design case.

#### Sections

**`meridional_curves`**\
Controls the hub and shroud meridional profile points and curve resolution.
| Field | Type | Description |
| --- | --- | --- |
| `res` | `int` | Number of sampling points along the meridional curves, this will also be the blade's suction and pressure surface resolutions. |
| `pt_h1`, `pt_h2` | `[float, float]` | Blade hub curve start/end points coordinates, `[z, r]`, axial and radial values in metres. |
| `pt_s1`, `pt_s2` | `[float, float]` | Blade shroud curve start/end points coordinates, `[z, r]`, axial and radial values in metres. |

**`inlet`**\
Sets the inlet extension length and resolution of the line.
| Field | Type | Description |
| --- | --- | --- |
| `l` | `float` | Inlet length in metres. |
| `res` | `int` | Inlet line resolution. |

**`outlet`**\
Sets the outlet extension length and resolution of the line.
| Field | Type | Description |
| --- | --- | --- |
| `l` | `float` | Outlet length in metres. |
| `res` | `int` | Outlet line resolution. |

**`blade`**\
Configures global blade settings.
| Field | Type | Description |
| --- | --- | --- |
| `n_blades` | `int` | Number of blades. |
| `tip_clrance` | `float` | (Optional) Tip clearance gap in metres. |
| `theta_direct` | `1` or `-1` | Blade theta direction. |
| `theta_start` | `float` | Starting angular position, in degrees. |
| `span_dens` | `int` | Spanwise density of the blade. |

#### Example
```json
{
    "meridional_curves": {
        "res": 500,
        "pt_h1": [0.0, 0.02],
        "pt_h2": [0.04, 0.065],
        "pt_s1": [0.0, 0.04],
        "pt_s2": [0.032, 0.065]
    },
    "inlet": {
        "l": 0.01,
        "res": 2
    },
    "outlet": {
        "l": 0.02,
        "res": 2
    },
    "blade": {
        "n_blades": 11,
        "tip_clrance": 0.0003,
        "theta_direct": -1,
        "theta_start": 0,
        "span_dens": 10
    }
}
```

### `blade_span_frac.json`
Defines span-wise (`0.0` to `1.0`) curve definitions and blade profile point
indices across the blade span.

> #### Requirements
> - **Required keys:** `0.0` and `1.0` must always be present.
> - **Third span fraction:** Include one additional span fraction key between `0.0` and `1.0`, eg. `0.5`.
> - **Optional:** Add extra span fraction keys as needed, must be within `0.0` and `1.0`.

#### Structure Per Span Fraction

**`beta`**\
Blade angle (beta) curve configuration.
| Field | Type | Description |
| --- | --- | --- |
| `distrib` | `constant` or `bspline` | Curve distribution type. |
| `val` | `float` | The constant beta value in degrees, only needed when `distrib == constant`. |
| `deg` | `int` |  The B-spline degree, only when `distrib == bspline`. |
| `ctrl_pts` | a list of `[float, float]` | List of control points of the B-spline curve, `[streamwise fraction, beta value]`. Note that `streamwise fraction` must be between `0.0` and `1.0`, and `beta value` is in degrees. |

**`t_b`**\
Blade thickness curve configuration.
| Field | Type | Description |
| --- | --- | --- |
| `distrib` | `constant` or `bspline` | Curve distribution type. |
| `val` | `float` | The constant thickness value in metres, only needed when `distrib == constant`. |
| `deg` | `int` |  The B-spline degree, only when `distrib == bspline`. |
| `ctrl_pts` | a list of `[float, float]` | List of control points of the B-spline curve, `[streamwise fraction, thickness value]`. Note that `streamwise fraction` must be between `0.0` and `1.0`, and `thickness value` is in metres. |

**`blade_prof`**\
Blade profile configuration.
| Field | Type | Description |
| --- | --- | --- |
| `i_pt_LE` | `int` | Points from the leading edge of the blade profile, must be less than the resolution of the blade profile. |
| `i_pt_TE` | `int` | Points from the trailing edge of the blade profile, must be less than the resolution of the blade profile. |

#### Example
```json
{
    "0.0": {
        "beta": {
            "distrib": "bspline",
            "deg": 3,
            "ctrl_pts": [
                [0.0, 0.0], [0.2, 20.0], [0.3, 13.0], [0.6, 5.0], [1.0, 3.0]
            ]
        },
        "t_b": {
            "distrib": "bspline", "deg": 3,
            "ctrl_pts": [
                [0.0, 0.003], [0.2, 0.002], [0.3, 0.0015], [0.6, 0.0015], [1.0, 0.001]
            ]
        },
        "blade_prof": {"i_pt_LE": 40, "i_pt_TE": 100}
    },
    "0.5": {
        "beta": {
            "distrib": "bspline",
            "deg": 3,
            "ctrl_pts": [
                [0, 0], [0.2, 20], [0.3, 13], [0.6, 5], [1, 3]
            ]
        },
        "t_b": {
            "distrib": "bspline",
            "deg": 3,
            "ctrl_pts": [
                [0, 0.003], [0.2, 0.002], [0.3, 0.0015], [0.6, 0.0015], [1, 0.001]
            ]
        },
        "blade_prof": {"i_pt_LE": 40, "i_pt_TE": 100}
    },
    "1.0": {
        "beta": {
            "distrib": "bspline",
            "deg": 3,
            "ctrl_pts": [
                [0, 0], [0.2, 20], [0.3, 13], [0.6, 5], [1, 3]
            ]
        },
        "t_b": {
            "distrib": "bspline",
            "deg": 3,
            "ctrl_pts": [
                [0, 0.003], [0.2, 0.002], [0.3, 0.0015], [0.6, 0.0015], [1, 0.001]
            ]
        },
        "blade_prof": {"i_pt_LE": 40, "i_pt_TE": 100}
    }
}
```

### `splitter_blades/`
All the splitter blade `.json` configurations store in this directory, each
file contains the setup detail for a splitter blade that will be labelled
as the stem of the file,
e.g.'filename = `splitter1.json` -> splitter label = `splitter1`'.

#### Section

**`settings`**\
Splitter blade settings.
| Field | Type | Description |
| --- | --- | --- |
| `offset` | `float` | Offset factor from the blade, should be between 0 to 2. |
| `i_pt` | `int` | The index number on the streamlines the splitter will starts from. |

#### Structure Per Span Fraction

**`blade_prof`**\
Blade profile configuration.
| Field | Type | Description |
| --- | --- | --- |
| `i_pt_LE` | `int` | Points from the leading edge of the blade profile, must be less than the resolution of the blade profile. |
| `i_pt_TE` | `int` | Points from the trailing edge of the blade profile, must be less than the resolution of the blade profile. |

> - **Span fractions:** Must match the span fractions specified in `blade_span_frac.json`.

#### Example
```json
{
    "settings": {"offset": 0.6, "i_pt": 100},
    "span_frac": {
        "0.0": {
            "blade_prof": {"i_pt_LE": 60, "i_pt_TE": 100}
        },
        "0.5": {
            "blade_prof": {"i_pt_LE": 60, "i_pt_TE": 100}
        },
        "1.0": {
            "blade_prof": {"i_pt_LE": 60, "i_pt_TE": 100}
        }
    }
}
```

## Command Line Interface Reference

### Run
| Flag | Argument | Type | Description |
| --- | --- | --- | --- |
| `-r`, `--run` | `---` | `---` | Run calculations, must be in the `/parameters` directory. |
| `-c`, `--config` | `PATH/TO/DIRECTORY` | `Path/str` | Run calculations in the specified directory. |
| `--single-pass` | `---` | `---` | Create the single passage solid. |
| `--full-impeller` | `---` | `---` | Create the full impeller. |
| `--solids` | `---` | `---` | Create components solids. |
| `--override` | `---` | `---` | Override configuration files validation checks. |

### Values
| Flag | Argument | Type | Description |
| --- | --- | --- | --- |
| `--span-frac` | `SPAN_FRACTION...` | `float` | Specify span fraction(s). |
| `--stream-frac` | `STREAM_FRACTION...` | `float` | Specify streamwise fraction(s). |

### Plot
| Flag | Argument | Type | Description |
| --- | --- | --- | --- |
| `--plot-meridional` | `---` | `---` | Plot the meridional profile. |
| `--plot-ang-distrib` | `---` | `---` | Plot the blade's angle distributions. |
| `--plot-tb-distrib` | `---` | `---` | Plot blade thickness distribution. |
| `--plot-blade-prof` | `---` | `---` | Plot blade profile. |
| `--plot-blade-cascade` | `---` | `---` | Plot blade cascade. |
| `--plot-all` | `---` | `---` | Plot all design profiles. |
| `--save-plots` | `---` | `---` | Save all plotted figures. |

### Show
| Flag | Argument | Type | Description |
| --- | --- | --- | --- |
| `-p`, `--preview` | `---` | `---` | Preview created geometries. |
| `--edges` | `---` | `---` | Show edges in preview. |

### Export
| Flag | Argument | Type | Description |
| --- | --- | --- | --- |
| `--export-for-mesh` | `---` | `---` | Export single passage as `STEP` file that is ready for meshing. |
| `-o`, `--out` | `FILENAME` | `str` | Specify filename. |

### Help
| Flag | Argument | Type | Description |
| --- | --- | --- | --- |
| `-h`, `--help` | `---` | `---` | Show help message. |
