# TurboGen

A Turbomachineary design tool that generates the full component in 3D. The geometry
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
- Spanwise spline check at chosen stream fractions.
- 3D impeller, as a single passage or the full component, with each surface (SS, PS tip, hub, shroud, periodic) toggle on or off.

![Meridional profile](docs/assests/meridional_plot.png)
![Blade profile](docs/assests/blade_profile.png)
![Full impeller](docs/assests/full_impeller.png)
![Periodic passage](docs/assests/periodic_passage.png)

### Boundary Representation (BREP)
- Export the 3D geometry as `.step`, compatable with CAD tools.

## Roadmap
- Customisable blade angle and thickness distributions.
- CLI components.
