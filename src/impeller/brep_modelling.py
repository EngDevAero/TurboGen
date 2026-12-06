"""Contains functions for parametric boundary representation modelling."""

from numpy.linalg import LinAlgError
from build123d import (
    Axis,
    Line,
    Spline,
    BuildLine,
    Shell,
    Wire,
    Edge,
    export_step,
    Compound,
    revolve,
    Vertex,
    Vector,
    Polyline,
    Face,
)
from ocp_viewer import show
from typing import Literal
import numpy as np
import copy

from src.helpers import CoordinateConverter
from src.helpers.constants import (
    BREPParams,
    Coords3D,
    ImpBdaryDmainDict,
    ImpStreamlinesDict,
    ImpellerBladeDict,
    RotationDirect,
)


class BREPModelling:
    """
    Parameters
    ----------
    imp_design_vals: Dictionary containing data values at every calculated span fraction.
    d_periodic:      Theta value from the camber to periodic boundary (rad).

    Attributes
    ----------
    self.imp_design_vals: Dictionary containing data values at every calculated span fraction.
    self.brep_params:     Dictionary containing data values required for BREP construction.
    """

    def __init__(self, imp_design_vals, d_periodic: float, scale: float = 1000):
        self.imp_design_vals = imp_design_vals
        self.d_periodic = d_periodic
        self.scale = scale

        self.brep_params: BREPParams = {
            "splines": {
                "blade_surfs": {},
                "end_walls": {},
                "stlines": {},
            },
        }
        self.periodic_passage = {
            "end_walls": {},
            "blade_surfs": {},
            "inlet_dmain": {},
            "outlet_dmain": {},
        }

    def load_splines(
        self,
        theta_direct: RotationDirect,
        blade_vals: ImpellerBladeDict,
        blade_pass_dmain_vals: ImpBdaryDmainDict,
        inlet_dmain_vals: ImpBdaryDmainDict,
        outlet_dmain_vals: ImpBdaryDmainDict,
        inlet_dmain_stlines: ImpStreamlinesDict,
        outlet_dmain_stlines: ImpStreamlinesDict,
    ):
        """
        Convert coordinates of all splines that are necessary for the
        construction of the comonent from cylindrical to Cartesian
        and write it to self.brep_params.
        """
        # Blade surface
        self._blade_splines(theta_direct)

        # End walls
        self._blade_domain_end_wall_splines(
            theta_direct=theta_direct,
            blade_vals=blade_vals,
            blade_pass_dmain_vals=blade_pass_dmain_vals,
        )
        self._inlet_domain_end_wall_splines(
            theta_direct=theta_direct, inlet_dmain_vals=inlet_dmain_vals
        )
        self._outlet_domain_end_wall_splines(
            theta_direct=theta_direct, outlet_dmain_vals=outlet_dmain_vals
        )

        # Inlet/Outlet domain strealines
        self._inlet_domain_streamlines(
            theta_direct=theta_direct, inlet_dmain_stlines=inlet_dmain_stlines
        )
        self._outlet_domain_streamlines(
            theta_direct=theta_direct, outlet_dmain_stlines=outlet_dmain_stlines
        )

    def _blade_splines(self, theta_direct: RotationDirect):
        """
        Convert all blade surface cylindrical coordinates to Cartesian coordinates
        at every specified span fraction and write to self.brep_params.
        """
        blade_surfs = self.brep_params["splines"]["blade_surfs"]

        for key, value in self.imp_design_vals.items():
            blade_surfs[key] = {}

            blade_surfs[key]["SS"] = (
                CoordinateConverter.cylindrical_to_cartesian_coordinates(
                    x=self.imp_design_vals[key]["x_arr"],
                    r=self.imp_design_vals[key]["r_arr"],
                    theta=theta_direct * self.imp_design_vals[key]["SS"],
                )
            )
            blade_surfs[key]["PS"] = (
                CoordinateConverter.cylindrical_to_cartesian_coordinates(
                    x=self.imp_design_vals[key]["x_arr"],
                    r=self.imp_design_vals[key]["r_arr"],
                    theta=theta_direct * self.imp_design_vals[key]["PS"],
                )
            )

    def _blade_domain_end_wall_splines(
        self,
        theta_direct: RotationDirect,
        blade_vals: ImpellerBladeDict,
        blade_pass_dmain_vals: ImpBdaryDmainDict,
    ):
        """
        Convert blade cambers coordinates at end walls from cylindrical coordinates
        to Cartesian coordinates at every specified span fraction and write to
        self.brep_params.
        """
        end_walls = self.brep_params["splines"]["end_walls"]

        end_walls["hub_camber"] = (
            CoordinateConverter.cylindrical_to_cartesian_coordinates(
                x=blade_vals["0"]["x_arr"],
                r=blade_vals["0"]["r_arr"],
                theta=theta_direct * blade_vals["0"]["camber"],
            )
        )
        end_walls["tip_camber"] = (
            CoordinateConverter.cylindrical_to_cartesian_coordinates(
                x=blade_vals["1"]["x_arr"],
                r=blade_vals["1"]["r_arr"],
                theta=theta_direct * blade_vals["1"]["camber"],
            )
        )
        end_walls["shroud_camber"] = (
            CoordinateConverter.cylindrical_to_cartesian_coordinates(
                x=blade_pass_dmain_vals["shroud_wall"]["x_arr"],
                r=blade_pass_dmain_vals["shroud_wall"]["r_arr"],
                theta=theta_direct * blade_vals["1"]["camber"],
            )
        )

    def _inlet_domain_end_wall_splines(
        self, theta_direct: RotationDirect, inlet_dmain_vals: ImpBdaryDmainDict
    ):
        """
        Convert inlet domain coordinates at mid point of the end walls from cylindrical
        coordinates to Cartesian coordinates at every specified span fraction and write to
        self.brep_params.
        """
        end_walls = self.brep_params["splines"]["end_walls"]

        end_walls["inlet_hub_mid_sect"] = (
            CoordinateConverter.cylindrical_to_cartesian_coordinates(
                x=inlet_dmain_vals["hub_wall"]["x_arr"],
                r=inlet_dmain_vals["hub_wall"]["r_arr"],
                theta=theta_direct * inlet_dmain_vals["hub_wall"]["mid_pt_arr"],
            )
        )
        end_walls["inlet_tip_mid_sect"] = (
            CoordinateConverter.cylindrical_to_cartesian_coordinates(
                x=inlet_dmain_vals["tip_surf"]["x_arr"],
                r=inlet_dmain_vals["tip_surf"]["r_arr"],
                theta=theta_direct * inlet_dmain_vals["tip_surf"]["mid_pt_arr"],
            )
        )
        end_walls["inlet_shroud_mid_sect"] = (
            CoordinateConverter.cylindrical_to_cartesian_coordinates(
                x=inlet_dmain_vals["shroud_wall"]["x_arr"],
                r=inlet_dmain_vals["shroud_wall"]["r_arr"],
                theta=theta_direct * inlet_dmain_vals["shroud_wall"]["mid_pt_arr"],
            )
        )

    def _inlet_domain_streamlines(
        self, theta_direct: RotationDirect, inlet_dmain_stlines: ImpStreamlinesDict
    ):
        """
        Convert inlet domain streamline coordinates at mid point from cylindrical
        coordinates to Cartesian coordinates at every specified span fraction and write
        every streamlines coordinates to self.brep_params as a single list.
        """
        self.brep_params["splines"]["stlines"]["inlet_dmain"] = []

        inlet_dmain = self.brep_params["splines"]["stlines"]["inlet_dmain"]
        for span_frac, vals in inlet_dmain_stlines.items():
            inlet_dmain.append(
                [
                    CoordinateConverter.cylindrical_to_cartesian_coordinates(
                        x=inlet_dmain_stlines[span_frac]["x_arr"],
                        r=inlet_dmain_stlines[span_frac]["r_arr"],
                        theta=theta_direct
                        * inlet_dmain_stlines[span_frac]["theta_mid_arr"],
                    )
                ]
            )
        return

    def _outlet_domain_end_wall_splines(
        self, theta_direct: RotationDirect, outlet_dmain_vals: ImpBdaryDmainDict
    ):
        """
        Convert outlet domain coordinates at mid point of the end walls from cylindrical
        coordinates to Cartesian coordinates at every specified span fraction and write to
        self.brep_params.
        """
        end_walls = self.brep_params["splines"]["end_walls"]

        end_walls["outlet_hub_mid_sect"] = (
            CoordinateConverter.cylindrical_to_cartesian_coordinates(
                x=outlet_dmain_vals["hub_wall"]["x_arr"],
                r=outlet_dmain_vals["hub_wall"]["r_arr"],
                theta=theta_direct * outlet_dmain_vals["hub_wall"]["mid_pt_arr"],
            )
        )
        end_walls["outlet_tip_mid_sect"] = (
            CoordinateConverter.cylindrical_to_cartesian_coordinates(
                x=outlet_dmain_vals["tip_surf"]["x_arr"],
                r=outlet_dmain_vals["tip_surf"]["r_arr"],
                theta=theta_direct * outlet_dmain_vals["tip_surf"]["mid_pt_arr"],
            )
        )
        end_walls["outlet_shroud_mid_sect"] = (
            CoordinateConverter.cylindrical_to_cartesian_coordinates(
                x=outlet_dmain_vals["shroud_wall"]["x_arr"],
                r=outlet_dmain_vals["shroud_wall"]["r_arr"],
                theta=theta_direct * outlet_dmain_vals["shroud_wall"]["mid_pt_arr"],
            )
        )

    def _outlet_domain_streamlines(
        self, theta_direct: RotationDirect, outlet_dmain_stlines: ImpStreamlinesDict
    ):
        """
        Convert outlet domain streamline coordinates at mid point from cylindrical
        coordinates to Cartesian coordinates at every specified span fraction and write
        every streamlines coordinates to self.brep_params as a single list.
        """
        self.brep_params["splines"]["stlines"]["outlet_dmain"] = []
        outlet_dmain = self.brep_params["splines"]["stlines"]["outlet_dmain"]
        for span_frac, vals in outlet_dmain_stlines.items():
            outlet_dmain.append(
                [
                    CoordinateConverter.cylindrical_to_cartesian_coordinates(
                        x=outlet_dmain_stlines[span_frac]["x_arr"],
                        r=outlet_dmain_stlines[span_frac]["r_arr"],
                        theta=theta_direct
                        * outlet_dmain_stlines[span_frac]["theta_mid_arr"],
                    )
                ]
            )
        return

    def end_wall_surfaces(self):
        """
        Revolve all end wall splines around the z axis that is stored in
        self.brep_params.
        """
        # Spline name to surface name
        name_pairs = {
            "hub_camber": "hub_wall",
            "tip_camber": "tip_surf",
            "shroud_camber": "shroud_wall",
            "inlet_hub_mid_sect": "inlet_hub_wall",
            "inlet_tip_mid_sect": "inlet_tip_surf",
            "inlet_shroud_mid_sect": "inlet_shroud_wall",
            "outlet_hub_mid_sect": "outlet_hub_wall",
            "outlet_tip_mid_sect": "outlet_tip_surf",
            "outlet_shroud_mid_sect": "outlet_shroud_wall",
        }

        self.end_walls_surfs = []
        for key, spline in self.brep_params["splines"]["end_walls"].items():
            name = name_pairs.get(key, key)  # Fall back to key itself
            self._end_wall(name, spline)
        return self.end_walls_surfs

    def _end_wall(self, surf_name: str, spline_coords: Coords3D):
        """
        Build the end wall by revolving the mid spline around the Z-axis,
        the surface and its four conners will be stored in self.periodic_passage.

        The vertices are only for referencing, they are NOT the exact
        representation of the corners.
        """
        pts_list = self._convert_to_point_list(spline_coords)
        spline = Spline(*pts_list)
        d_theta = np.degrees(self.d_periodic)

        start = spline.rotate(Axis.Z, -d_theta)
        end = spline.rotate(Axis.Z, d_theta)
        corners = {
            "corner_inlet_1": start @ 0,
            "corner_outlet_1": start @ 1,
            "corner_inlet_2": end @ 0,
            "corner_outlet_2": end @ 1,
        }

        # Label all four corners
        vertices = []
        for corner_name, pt in corners.items():
            vertex = Vertex(pt.X, pt.Y, pt.Z)
            vertex.label = corner_name
            vertices.append(vertex)

        # Revolve surface around Z-axis
        surf = self._get_surface_revolved_spline_both_sides(spline)
        surf.label = surf_name

        self.periodic_passage["end_walls"][surf_name] = {
            "surf": surf,
            "vertices": vertices,
        }

    def blade_surfaces(self):
        blade_splines = self.brep_params["splines"]["blade_surfs"]

        SS_spline_list = []
        PS_spline_list = []
        for key, value in blade_splines.items():
            SS_spline = blade_splines[key]["SS"]
            PS_spline = blade_splines[key]["PS"]
            SS_pts_list = self._convert_to_point_list(SS_spline)
            PS_pts_list = self._convert_to_point_list(PS_spline)
            SS_spline_list.append(Spline(*SS_pts_list))
            PS_spline_list.append(Spline(*PS_pts_list))

        print(SS_spline_list[0] @ 0)  # LE at hub
        print(SS_spline_list[-1] @ 0)  # LE at tip
        print(SS_spline_list[0] @ 1)  # TE at hub
        print(SS_spline_list[-1] @ 1)  # TE at tip

        # Blade surface
        SS = self._create_surface(SS_spline_list)
        PS = self._create_surface(PS_spline_list)
        SS.label = "SS"
        PS.label = "PS"

        def _blade_surface_point(
            pt_name: Literal["LE_at_hub", "TE_at_hub", "LE_at_tip", "TE_at_tip"],
        ):
            pts = {
                "LE_at_hub": ["0", 0],
                "TE_at_hub": ["0", -1],
                "LE_at_tip": ["1", 0],
                "TE_at_tip": ["1", -1],
            }
            span_frac = pts[pt_name][0]
            pt_idx = pts[pt_name][1]

            pt = []
            for i in self.brep_params["splines"]["blade_surfs"][span_frac]["SS"]:
                pt.append(i[pt_idx] * self.scale)
            vertex = Vertex(pt[0], pt[1], pt[2])
            vertex.label = pt_name
            return vertex

        # Vertices
        LE_at_hub = _blade_surface_point("LE_at_hub")
        TE_at_hub = _blade_surface_point("TE_at_hub")
        LE_at_tip = _blade_surface_point("LE_at_tip")
        TE_at_tip = _blade_surface_point("TE_at_tip")

        self.periodic_passage["blade_surfs"] = {
            "SS": SS,
            "PS": PS,
            "LE_at_hub": LE_at_hub,
            "TE_at_hub": TE_at_hub,
            "LE_at_tip": LE_at_tip,
            "TE_at_tip": TE_at_tip,
        }
        return SS, PS

    def inlet_domain_faces(self):
        """Using the inlet domain streamlines to construct the faces."""
        arcs_tip_surf = self._get_leading_trailing_arcs("inlet_tip_surf")
        arcs_shroud_wall = self._get_leading_trailing_arcs("inlet_shroud_wall")

        if not (arcs_tip_surf or arcs_shroud_wall):
            raise ValueError(
                "Failed to create inlet domain faces: unable to retrieve end walls edges"
            )

        # Create faces
        inlet_face = self._get_surface_from_streamlines("inlet_dmain", 1)
        outlet_face = self._get_surface_from_streamlines("inlet_dmain", 0)
        shroud_inlet_face = Shell.make_loft(
            [Wire(arcs_tip_surf[0]), Wire(arcs_shroud_wall[0])], ruled=True
        )
        shroud_outlet_face = Shell.make_loft(
            [Wire(arcs_tip_surf[1]), Wire(arcs_shroud_wall[1])], ruled=True
        )

        inlet_face.label = "inlet_face"
        outlet_face.label = "outlet_face"
        shroud_inlet_face.label = "shroud_inlet_face"
        shroud_outlet_face.label = "shroud_outlet_face"

        self.periodic_passage["inlet_dmain"]["inlet_face"] = inlet_face
        self.periodic_passage["inlet_dmain"]["outlet_face"] = outlet_face
        self.periodic_passage["inlet_dmain"]["shroud_inlet_face"] = shroud_inlet_face
        self.periodic_passage["inlet_dmain"]["shroud_outlet_face"] = shroud_outlet_face

    def outlet_domain_faces(self):
        """Using the inlet domain streamlines to construct the faces."""
        arcs_tip_surf = self._get_leading_trailing_arcs("outlet_tip_surf")
        arcs_shroud_wall = self._get_leading_trailing_arcs("outlet_shroud_wall")

        if not (arcs_tip_surf or arcs_shroud_wall):
            raise ValueError(
                "Failed to create outlet domain faces: unable to retrieve end walls edges"
            )

        # Create faces
        inlet_face = self._get_surface_from_streamlines("outlet_dmain", 0)
        outlet_face = self._get_surface_from_streamlines("outlet_dmain", 1)
        shroud_inlet_face = Shell.make_loft(
            [Wire(arcs_tip_surf[0]), Wire(arcs_shroud_wall[0])], ruled=True
        )
        shroud_outlet_face = Shell.make_loft(
            [Wire(arcs_tip_surf[1]), Wire(arcs_shroud_wall[1])], ruled=True
        )

        inlet_face.label = "inlet_face"
        outlet_face.label = "outlet_face"
        shroud_inlet_face.label = "shroud_inlet_face"
        shroud_outlet_face.label = "shroud_outlet_face"

        self.periodic_passage["outlet_dmain"]["inlet_face"] = inlet_face
        self.periodic_passage["outlet_dmain"]["outlet_face"] = outlet_face
        self.periodic_passage["outlet_dmain"]["shroud_inlet_face"] = shroud_inlet_face
        self.periodic_passage["outlet_dmain"]["shroud_outlet_face"] = shroud_outlet_face

    def _get_surface_from_streamlines(
        self, dmain: Literal["inlet_dmain", "outlet_dmain"], idx: Literal[0, 1]
    ):
        """
        Create a spline from every first/final points on the streamlines, then
        revolve it around the Z-axis to get the surface.

        Parameters
        ----------
        dmain: Decides whether to get the streamlines from inlet/outlet domain.
        idx:   Extract the first/final points on the streamline.
        """
        dmain = self.brep_params["splines"]["stlines"][dmain]

        pts = []
        for stline in dmain:
            # stline[0] is only for extracting the values in the 1x1 list
            pts_list = self._convert_to_point_list(stline[0])
            pts.append(Spline(*pts_list) @ idx)
        spline = Spline(*pts)
        return self._get_surface_revolved_spline_both_sides(spline)

    def _get_surface_revolved_spline_both_sides(
        self, spline, rad: float | None = None, axis=Axis.Z
    ):
        """
        Rotate the spline in the negative direction then revolves it to the
        positive direction twice that degrees, which is equivalent to rotating
        the spline in both directions. Return the surface at the end.
        """
        if rad:
            deg = np.degrees(rad)
        else:
            deg = np.degrees(self.d_periodic)
        start = spline.rotate(axis, -deg)
        return Shell.revolve(start, deg * 2, axis)

    def _get_leading_trailing_arcs(self, surf_name: str):
        vertices = self.periodic_passage["end_walls"][surf_name]["vertices"]
        surf = self.periodic_passage["end_walls"][surf_name]["surf"]

        arc_leading = self._get_edge(surf, vertices[0], vertices[2])
        arc_trailing = self._get_edge(surf, vertices[1], vertices[3])
        return arc_leading, arc_trailing

    def _get_edge(self, surf, vertex1, vertex2, toler: float = 1e-6):
        pt1, pt2 = (
            Vector(vertex1.X, vertex1.Y, vertex1.Z),
            Vector(vertex2.X, vertex2.Y, vertex2.Z),
        )

        for edge in surf.edges():
            pt_s, pt_e = edge @ 0, edge @ 1  # Starting and ending point of the edge

            # Forward and backward check as the order of the two corners does
            # not matter.
            forward = (pt_s - pt1).length < toler and (pt_e - pt2).length < toler
            backward = (pt_s - pt2).length < toler and (pt_e - pt1).length < toler
            if forward or backward:
                return edge

    def _convert_to_point_list(self, spline_coords: Coords3D) -> list[Coords3D]:
        """
        Convert the 3 separate arrays of coordinates (3D) to a list of points with
        3D coordinates.
        """
        pts_list = []
        for pt in np.column_stack(spline_coords):
            pts_list.append(
                (
                    float(pt[0] * self.scale),
                    float(pt[1] * self.scale),
                    float(pt[2]) * self.scale,
                )
            )
        return pts_list

    def _create_surface(self, splines):
        wires = []
        for spline in splines:
            wire = Wire(spline)
            wires.append(wire)

        return Shell.make_loft(wires, ruled=False)

    def periodic_passage_with_labels(self):
        # self.periodic_passage = (
        #     list(self.end_walls_surfs)
        #     + list(self.blade_surfs)
        #     + list(self.end_walls_pts)
        # )
        return

    # def build_periodic_passage(self):
    #     self._passage_surfs = list(self.end_walls_surfs) + list(self.blade_surfs)

    # def full_impeller_surfaces(self, n_blades: int):
    #     pitch = 360 / n_blades
    #     copies = []
    #     for n in range(n_blades):
    #         for s in self._passage_surfs:
    #             c = copy.copy(s).rotate(Axis.Z, n * pitch)
    #             copies.append(c)
    #     self.full_imp_surfs = Compound(children=copies, label="full_impeller")

    def show_periodic_passage(self):
        groups = []

        # Group end walls
        for name, vals in self.periodic_passage["end_walls"].items():
            group = Compound(children=[vals["surf"], *vals["vertices"]], label=name)
            groups.append(group)

        # Group blade surfaces
        blade_surfs = []
        for name, surf in self.periodic_passage["blade_surfs"].items():
            blade_surfs.append(surf)
        blade_surfs_group = Compound(children=blade_surfs, label="blade_surfs")
        groups.append(blade_surfs_group)

        # Group inlet domain faces
        inlet_dmain_faces = []
        for name, face in self.periodic_passage["inlet_dmain"].items():
            inlet_dmain_faces.append(face)
        inlet_dmain_group = Compound(
            children=inlet_dmain_faces, label="inlet_dmain_faces"
        )
        groups.append(inlet_dmain_group)

        # Group outlet domain faces
        outlet_dmain_faces = []
        for name, face in self.periodic_passage["outlet_dmain"].items():
            outlet_dmain_faces.append(face)
        outlet_dmain_group = Compound(
            children=outlet_dmain_faces, label="outlet_dmain_faces"
        )
        groups.append(outlet_dmain_group)

        show(groups)

    # def show_full_impeller(self):
    #     if self.full_imp_surfs:
    #         show(self.full_imp_surfs)

    def export_periodic_passage(self, file_name: str = "periodic_passage.step"):
        passage = Compound(children=self.periodic_passage, label="periodic_passage")
        export_step(passage, file_name)

    def export_full_impeller(self, blades, file_name: str = "full_impeller.step"):
        blade_compounds = []
        for n, surfs in blades.items():
            blade_compounds.append(
                Compound(children=list(surfs.values()), label=f"blade_{n}")
            )
        full_imp = Compound(children=blade_compounds, label="full_impeller")
        export_step(full_imp, file_name)
