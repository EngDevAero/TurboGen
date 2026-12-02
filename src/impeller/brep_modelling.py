"""Contains functions for parametric boundary representation modelling."""

from math import floor
from build123d import (
    Axis,
    Line,
    Spline,
    BuildLine,
    Shell,
    Wire,
    export_step,
    Compound,
    revolve,
)
import numpy as np
import copy

from src.helpers import CoordinateConverter
from src.helpers.constants import Coords3D


class BREPModelling:
    """
    Parameters
    ----------
    imp_design:
    imp_design_vals: Dictionary containing data values at every calculated span fraction.

    Attributes
    ----------
    """
    def __init__(self, imp_design, imp_design_vals):
        self.imp_design = imp_design
        self.imp_design_vals = imp_design_vals

        self._init_brep_params()

    def _init_brep_params(self):
        """
        Create a formatted dictionary to store all required data to construct
        the component in BREP.
        """
        self.brep_params = {
            "splines": {
                "bdary": {},
                "blade": {},
            },
            "single_passage": {
                "d_theta": self.imp_design.d_periodic,
            },
        }

    def load_splines(self, theta_direct):
        self._blade_splines(theta_direct)
        self._blade_domain_splines(theta_direct)
        self._inlet_domain_splines(theta_direct)
        self._outlet_domain_splines(theta_direct)

    def _blade_splines(self, theta_direct):
        spline_blade = self.brep_params["splines"]["blade"]
        for key, value in self.imp_design_vals.items():
            spline_blade[key] = {}

            # Suction surfaces
            spline_blade[key]["SS"] = (
                CoordinateConverter.cylindrical_to_cartesian_coordinates(
                    x=self.imp_design_vals[key]["x_arr"],
                    r=self.imp_design_vals[key]["r_arr"],
                    theta=theta_direct * self.imp_design_vals[key]["SS"],
                )
            )

            # Pressure surfaces
            spline_blade[key]["PS"] = (
                CoordinateConverter.cylindrical_to_cartesian_coordinates(
                    x=self.imp_design_vals[key]["x_arr"],
                    r=self.imp_design_vals[key]["r_arr"],
                    theta=theta_direct * self.imp_design_vals[key]["PS"],
                )
            )

    def _blade_domain_splines(self, theta_direct):
        spline_bdary = self.brep_params["splines"]["bdary"]

        # Hub wall
        spline_bdary["hub_camber"] = (
            CoordinateConverter.cylindrical_to_cartesian_coordinates(
                x=self.imp_design.blade["0"]["x_arr"],
                r=self.imp_design.blade["0"]["r_arr"],
                theta=theta_direct * self.imp_design.blade["0"]["camber"],
            )
        )

        # Tip surface
        spline_bdary["tip_camber"] = (
            CoordinateConverter.cylindrical_to_cartesian_coordinates(
                x=self.imp_design.blade["1"]["x_arr"],
                r=self.imp_design.blade["1"]["r_arr"],
                theta=theta_direct * self.imp_design.blade["1"]["camber"],
            )
        )

        # Shroud wall
        spline_bdary["shroud_camber"] = (
            CoordinateConverter.cylindrical_to_cartesian_coordinates(
                x=self.imp_design.blade_pass_dmain["shroud_wall"]["x_arr"],
                r=self.imp_design.blade_pass_dmain["shroud_wall"]["r_arr"],
                theta=theta_direct * self.imp_design.blade["1"]["camber"],
            )
        )

    def _inlet_domain_splines(self, theta_direct):
        spline_bdary = self.brep_params["splines"]["bdary"]

        # Hub wall
        spline_bdary["inlet_hub_mid_sect"] = (
            CoordinateConverter.cylindrical_to_cartesian_coordinates(
                x=self.imp_design.inlet_dmain["hub_wall"]["x_arr"],
                r=self.imp_design.inlet_dmain["hub_wall"]["r_arr"],
                theta=theta_direct
                * self.imp_design.inlet_dmain["hub_wall"]["mid_pt_arr"],
            )
        )

        # Tip surface
        spline_bdary["inlet_tip_mid_sect"] = (
            CoordinateConverter.cylindrical_to_cartesian_coordinates(
                x=self.imp_design.inlet_dmain["tip_surf"]["x_arr"],
                r=self.imp_design.inlet_dmain["tip_surf"]["r_arr"],
                theta=theta_direct
                * self.imp_design.inlet_dmain["tip_surf"]["mid_pt_arr"],
            )
        )

        # Shroud wall
        spline_bdary["inlet_shroud_mid_sect"] = (
            CoordinateConverter.cylindrical_to_cartesian_coordinates(
                x=self.imp_design.inlet_dmain["shroud_wall"]["x_arr"],
                r=self.imp_design.inlet_dmain["shroud_wall"]["r_arr"],
                theta=theta_direct
                * self.imp_design.inlet_dmain["shroud_wall"]["mid_pt_arr"],
            )
        )

    def _outlet_domain_splines(self, theta_direct):
        spline_bdary = self.brep_params["splines"]["bdary"]

        # Hub wall
        spline_bdary["outlet_hub_mid_sect"] = (
            CoordinateConverter.cylindrical_to_cartesian_coordinates(
                x=self.imp_design.outlet_dmain["hub_wall"]["x_arr"],
                r=self.imp_design.outlet_dmain["hub_wall"]["r_arr"],
                theta=theta_direct
                * self.imp_design.outlet_dmain["hub_wall"]["mid_pt_arr"],
            )
        )

        # Tip surface
        spline_bdary["outlet_tip_mid_sect"] = (
            CoordinateConverter.cylindrical_to_cartesian_coordinates(
                x=self.imp_design.outlet_dmain["tip_surf"]["x_arr"],
                r=self.imp_design.outlet_dmain["tip_surf"]["r_arr"],
                theta=theta_direct
                * self.imp_design.outlet_dmain["tip_surf"]["mid_pt_arr"],
            )
        )

        # Shroud surface
        spline_bdary["outlet_shroud_mid_sect"] = (
            CoordinateConverter.cylindrical_to_cartesian_coordinates(
                x=self.imp_design.outlet_dmain["shroud_wall"]["x_arr"],
                r=self.imp_design.outlet_dmain["shroud_wall"]["r_arr"],
                theta=theta_direct
                * self.imp_design.outlet_dmain["shroud_wall"]["mid_pt_arr"],
            )
        )

    def boundary_surfaces(self):
        self.bdary_surfs = []
        for key, spline in self.brep_params["splines"]["bdary"].items():
            self.bdary_surfs.append(self._revolve_spline_to_surface(spline))
        return self.bdary_surfs

    def _revolve_spline_to_surface(self, contour: Coords3D, scale: float = 1000):
        pts_list = []
        for pt in np.column_stack(contour):
            pts_list.append(
                (float(pt[0] * scale), float(pt[1] * scale), float(pt[2]) * scale)
            )
        spline = Spline(*pts_list)
        d_theta = np.degrees(self.brep_params["single_passage"]["d_theta"])
        start = spline.rotate(Axis.Z, -d_theta)
        return Shell.revolve(start, d_theta * 2, Axis.Z)

    def blade_surfaces(self, scale: float = 1000):
        blade_splines = self.brep_params["splines"]["blade"]

        SS_spline_list = []
        PS_spline_list = []
        for key, value in blade_splines.items():
            SS_pts_list = []
            PS_pts_list = []
            SS = blade_splines[key]["SS"]
            PS = blade_splines[key]["PS"]
            for pt in np.column_stack(SS):
                SS_pts_list.append(
                    (float(pt[0] * scale), float(pt[1] * scale), float(pt[2]) * scale)
                )
            for pt in np.column_stack(PS):
                PS_pts_list.append(
                    (float(pt[0] * scale), float(pt[1] * scale), float(pt[2]) * scale)
                )
            SS_spline_list.append(Spline(*SS_pts_list))
            PS_spline_list.append(Spline(*PS_pts_list))
        SS = self._create_surface(SS_spline_list)
        PS = self._create_surface(PS_spline_list)
        SS.label = "SS"
        PS.label = "PS"
        self.blade_surfs = SS, PS
        return SS, PS

    def _create_surface(self, splines):
        wires = []
        for spline in splines:
            wire = Wire(spline)
            wires.append(wire)

        return Shell.make_loft(wires, ruled=False)

    def full_impeller_surfaces(self, n_blades):
        passage = list(self.bdary_surfs) + list(self.blade_surfs)
        pitch = 360 / n_blades
        copies = []
        for n in range(n_blades):
            for s in passage:
                c = copy.copy(s).rotate(Axis.Z, n * pitch)
                copies.append(c)
        return Compound(children=copies, label="full_impeller")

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
