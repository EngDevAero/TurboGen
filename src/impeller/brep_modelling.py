"""Contains functions for parametric boundary representation modelling."""

from build123d import Spline, BuildLine, Shell, Wire, export_step, Compound
import numpy as np

from src.helpers.constants import Coords3D


class BREPModelling:
    def __init__(self, imp_3d):
        self.imp_3d = imp_3d

    def periodic_passage(self):
        surfaces = {}
        for name, spline in self.imp_3d["0"].items():
            splines = self._create_spline(spline)
            surface = self._create_surface(splines)
            surface.label = name
            surfaces[name] = surface
        return surfaces

    def full_impeller(self):
        blades = {}
        surfaces = {}
        for blade, surface in self.imp_3d.items():
            blade_name = f"blade_{int(blade) + 1}"
            blades[blade_name] = {}
            for name, spline in surface.items():
                if name in (
                    "SS",
                    "PS",
                    "hub_wall",
                    "inlet_hub_wall",
                    "outlet_hub_wall",
                ):
                    splines = self._create_spline(spline)
                    surface = self._create_surface(splines)
                    surface.label = name
                    blades[blade_name][name] = surface

        return blades

    def _create_spline(self, contours: Coords3D, n_pts: int = 30, scale=1000):
        """
        Create spline line from 3D contours.

        Parameters
        ----------
        contour: 3D contours one contour per row.
        n_pts:   Number of spline points.
        scale:   Scale from m to mm.
        """
        x, y, z = np.array(contours)
        n_rows = x.shape[0]
        n_cols = x.shape[1] - 1

        angs = np.linspace(0, np.pi, n_pts)
        cos_spacing = (1 - np.cos(angs)) / 2 * (n_cols)
        idx = np.unique(cos_spacing.astype(int))

        splines = []
        for row in range(n_rows):
            pts = np.column_stack((x[row, idx], y[row, idx], z[row, idx])) * scale
            pts_list = []
            for pt in pts:
                pts_list.append((float(pt[0]), float(pt[1]), float(pt[2])))
            spline = Spline(*pts_list)
            splines.append(spline)
        return splines

    def _create_surface(self, splines):
        wires = []
        for spline in splines:
            wire = Wire(spline)
            wires.append(wire)

        return Shell.make_loft(wires, ruled=False)

    def export_periodic_passage(
        self, surfaces, file_name: str = "periodic_passage.step"
    ):
        passage = Compound(children=list(surfaces.values()), label="periodic_passage")
        export_step(passage, file_name)

    def export_full_impeller(self, blades, file_name: str = "full_impeller.step"):
        blade_compounds = []
        for n, surfs in blades.items():
            blade_compounds.append(
                Compound(children=list(surfs.values()), label=f"blade_{n}")
            )
        full_imp = Compound(children=blade_compounds, label="full_impeller")
        export_step(full_imp, file_name)
