"""Contains functions for parametric boundary representation modelling."""

from numpy.linalg import LinAlgError
from build123d import (
    Axis,
    Line,
    Spline,
    BuildLine,
    Shell,
    Solid,
    Wire,
    Edge,
    export_step,
    Compound,
    revolve,
    Vertex,
    Vector,
    Polyline,
    Pos,
    Face,
    loft,
)

from typing import Literal
import numpy as np
import copy

from src.helpers import CoordinateConverter, Hooks

from src.constants.data_types import Coords3D
from src.constants.impeller_dict_types import (
    BREPParams,
    ImpDmainVals,
    ImpDesignVals,
    ImpDmainStlines,
    ImpBladeVals,
)
from src.constants.literal_types import EndWallCornerLabel, RotationDirect


class BREPModelling:
    """
    Parameters
    ----------
    imp_design_vals:    Dictionary containing data values at every calculated span fraction.
    d_periodic:         Theta value from the camber to periodic boundary (rad).
    theta_direct:       Theta direction.
    tip_clrance:        Blade tip clearance (m).
    scale:              Scaling factor for component.
    """

    def __init__(
        self,
        imp_design_vals: ImpDesignVals,
        d_periodic: float,
        theta_direct: RotationDirect,
        tip_clrance: float | None,
        scale: float = 1000,
    ):
        self.imp_design_vals = imp_design_vals
        self.d_periodic = d_periodic
        self.theta_direct: RotationDirect = theta_direct
        self.tip_clrance = tip_clrance
        self.scale = scale

        self.brep_params: BREPParams = {
            "splines": {
                "blade_surfs": {},
                "end_walls": {},
                "stlines": {},
            },
        }
        self.faces = {
            "inlet_dmain": {},
            "outlet_dmain": {},
            "blade_surfs": {},
            "blade_pass_surfs": {},
            "end_walls": {},
            "periodic_faces": {},
        }
        self.solids = {
            "shroud_inlet_dmain": {},
            "blade_pass_dmain": {},
            "blade": {},
            "shroud_blade_pass_dmain": {},
            "shroud_outlet_dmain": {},
        }

    def load_splines(
        self,
        blade_vals: ImpBladeVals,
        blade_pass_dmain_vals: ImpDmainVals,
        inlet_dmain_vals: ImpDmainVals,
        outlet_dmain_vals: ImpDmainVals,
        inlet_dmain_stlines: ImpDmainStlines,
        outlet_dmain_stlines: ImpDmainStlines,
        hooks: Hooks | None = None,
    ) -> None:
        """
        Convert coordinates of all splines that are necessary for the
        construction of the comonent from cylindrical to Cartesian
        and write it to self.brep_params.
        """
        if hooks and hooks.on_loading:
            hooks.on_loading(
                "Converting splines from cylindrical "
                "coordinates into Cartesian coordinates"
            )

        # Blade surface
        self._blade_splines()

        # End walls
        self._blade_domain_end_wall_splines(
            blade_vals=blade_vals,
            blade_pass_dmain_vals=blade_pass_dmain_vals,
        )
        self._inlet_domain_end_wall_splines(inlet_dmain_vals=inlet_dmain_vals)
        self._outlet_domain_end_wall_splines(outlet_dmain_vals=outlet_dmain_vals)

        # Inlet/Outlet domain strealines
        self._inlet_domain_streamlines(inlet_dmain_stlines=inlet_dmain_stlines)
        self._outlet_domain_streamlines(outlet_dmain_stlines=outlet_dmain_stlines)

        if hooks and hooks.on_stat_change:
            hooks.on_stat_change(f"{" "*4}Done.\n")

    def _blade_splines(self) -> None:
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
                    theta=self.theta_direct * self.imp_design_vals[key]["SS"],
                )
            )
            blade_surfs[key]["PS"] = (
                CoordinateConverter.cylindrical_to_cartesian_coordinates(
                    x=self.imp_design_vals[key]["x_arr"],
                    r=self.imp_design_vals[key]["r_arr"],
                    theta=self.theta_direct * self.imp_design_vals[key]["PS"],
                )
            )

    def _blade_domain_end_wall_splines(
        self,
        blade_vals: ImpBladeVals,
        blade_pass_dmain_vals: ImpDmainVals,
    ) -> None:
        """
        Convert blade cambers coordinates at end walls from cylindrical coordinates
        to Cartesian coordinates at every specified span fraction and write to
        self.brep_params.
        """
        end_walls = self.brep_params["splines"]["end_walls"]

        end_walls["hub_camber"] = (
            CoordinateConverter.cylindrical_to_cartesian_coordinates(
                x=blade_vals["0.0"]["x_arr"],
                r=blade_vals["0.0"]["r_arr"],
                theta=self.theta_direct * blade_vals["0.0"]["camber"],
            )
        )
        end_walls["tip_camber"] = (
            CoordinateConverter.cylindrical_to_cartesian_coordinates(
                x=blade_vals["1.0"]["x_arr"],
                r=blade_vals["1.0"]["r_arr"],
                theta=self.theta_direct * blade_vals["1.0"]["camber"],
            )
        )
        end_walls["shroud_camber"] = (
            CoordinateConverter.cylindrical_to_cartesian_coordinates(
                x=blade_pass_dmain_vals["shroud_wall"]["x_arr"],
                r=blade_pass_dmain_vals["shroud_wall"]["r_arr"],
                theta=self.theta_direct * blade_vals["1.0"]["camber"],
            )
        )

    def _inlet_domain_end_wall_splines(self, inlet_dmain_vals: ImpDmainVals) -> None:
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
                theta=self.theta_direct * inlet_dmain_vals["hub_wall"]["mid_pt_arr"],
            )
        )
        end_walls["inlet_shroud_mid_sect"] = (
            CoordinateConverter.cylindrical_to_cartesian_coordinates(
                x=inlet_dmain_vals["shroud_wall"]["x_arr"],
                r=inlet_dmain_vals["shroud_wall"]["r_arr"],
                theta=self.theta_direct * inlet_dmain_vals["shroud_wall"]["mid_pt_arr"],
            )
        )
        if self.tip_clrance:
            end_walls["inlet_tip_mid_sect"] = (
                CoordinateConverter.cylindrical_to_cartesian_coordinates(
                    x=inlet_dmain_vals["tip_surf"]["x_arr"],
                    r=inlet_dmain_vals["tip_surf"]["r_arr"],
                    theta=self.theta_direct
                    * inlet_dmain_vals["tip_surf"]["mid_pt_arr"],
                )
            )

    def _outlet_domain_end_wall_splines(self, outlet_dmain_vals: ImpDmainVals) -> None:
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
                theta=self.theta_direct * outlet_dmain_vals["hub_wall"]["mid_pt_arr"],
            )
        )
        end_walls["outlet_shroud_mid_sect"] = (
            CoordinateConverter.cylindrical_to_cartesian_coordinates(
                x=outlet_dmain_vals["shroud_wall"]["x_arr"],
                r=outlet_dmain_vals["shroud_wall"]["r_arr"],
                theta=self.theta_direct
                * outlet_dmain_vals["shroud_wall"]["mid_pt_arr"],
            )
        )
        if self.tip_clrance:
            end_walls["outlet_tip_mid_sect"] = (
                CoordinateConverter.cylindrical_to_cartesian_coordinates(
                    x=outlet_dmain_vals["tip_surf"]["x_arr"],
                    r=outlet_dmain_vals["tip_surf"]["r_arr"],
                    theta=self.theta_direct
                    * outlet_dmain_vals["tip_surf"]["mid_pt_arr"],
                )
            )

    def _inlet_domain_streamlines(self, inlet_dmain_stlines: ImpDmainStlines) -> None:
        """
        Convert inlet domain streamline coordinates at mid point from cylindrical
        coordinates to Cartesian coordinates at every specified span fraction and write
        every streamlines coordinates to self.brep_params as a single list.
        """
        self.brep_params["splines"]["stlines"]["inlet_dmain"] = []

        inlet_dmain = self.brep_params["splines"]["stlines"]["inlet_dmain"]
        for span_frac, vals in inlet_dmain_stlines.items():
            stline = CoordinateConverter.cylindrical_to_cartesian_coordinates(
                x=inlet_dmain_stlines[span_frac]["x_arr"],
                r=inlet_dmain_stlines[span_frac]["r_arr"],
                theta=self.theta_direct
                * inlet_dmain_stlines[span_frac]["theta_mid_arr"],
            )
            inlet_dmain.append([stline])

    def _outlet_domain_streamlines(self, outlet_dmain_stlines: ImpDmainStlines) -> None:
        """
        Convert outlet domain streamline coordinates at mid point from cylindrical
        coordinates to Cartesian coordinates at every specified span fraction and write
        every streamlines coordinates to self.brep_params as a single list.
        """
        self.brep_params["splines"]["stlines"]["outlet_dmain"] = []
        outlet_dmain = self.brep_params["splines"]["stlines"]["outlet_dmain"]
        for span_frac, vals in outlet_dmain_stlines.items():
            stline = CoordinateConverter.cylindrical_to_cartesian_coordinates(
                x=outlet_dmain_stlines[span_frac]["x_arr"],
                r=outlet_dmain_stlines[span_frac]["r_arr"],
                theta=self.theta_direct
                * outlet_dmain_stlines[span_frac]["theta_mid_arr"],
            )
            outlet_dmain.append([stline])

    def end_wall_faces(self) -> None:
        """
        Revolve all end wall splines around the z axis that is stored in
        self.brep_params.

        The 'end walls' includes: hub wall, shroud wall and
        tip surface (not an actual surface but for separating the main
        passage and tip clearance passage).
        """
        # Spline name to surface name
        label_pointers = {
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
            label = label_pointers.get(key, key)  # Fall back to key itself
            self._end_wall(label, spline)

    def _end_wall(self, surf_name: str, spline_coords: Coords3D) -> None:
        """
        Build the end wall by revolving the mid spline around the Z-axis,
        the surface and its four conners will be stored in self.faces.

        The vertices are only for referencing, they are NOT the exact
        representation of the corners.
        """
        pts_list = self._convert_to_point_list(spline_coords)
        spline = Spline(*pts_list)
        d_theta = np.degrees(self.d_periodic)

        # Find coordinates of the four corners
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

        self.faces["end_walls"][surf_name] = {
            "surf": surf,
            "vertices": vertices,
        }

    def blade_surface_faces(self) -> None:
        """Create blade's SS and PS and label it's corners for reference."""
        SS, PS = self._blade_SS_PS()
        LE_at_hub, TE_at_hub, LE_at_tip, TE_at_tip = self._blade_SS_corners()

        self.faces["blade_surfs"] = {
            "SS": SS,
            "PS": PS,
            "LE_at_hub": LE_at_hub,
            "TE_at_hub": TE_at_hub,
            "LE_at_tip": LE_at_tip,
            "TE_at_tip": TE_at_tip,
        }

    def _blade_SS_PS(self) -> tuple[Shell, Shell]:
        """Create the blade's SS and PS by lofting all blade profiles create spanwise."""
        blade_splines = self.brep_params["splines"]["blade_surfs"]

        SS_spline_list = []
        PS_spline_list = []
        for span_frac, _ in blade_splines.items():
            SS_spline = blade_splines[span_frac]["SS"]
            PS_spline = blade_splines[span_frac]["PS"]
            SS_pts_list = self._convert_to_point_list(SS_spline)
            PS_pts_list = self._convert_to_point_list(PS_spline)
            SS_spline_list.append(Spline(*SS_pts_list))
            PS_spline_list.append(Spline(*PS_pts_list))

        # Blade surface
        SS = self._create_surface(SS_spline_list)
        PS = self._create_surface(PS_spline_list)
        SS.label = "SS"
        PS.label = "PS"

        return SS, PS

    def _blade_SS_corners(self) -> tuple[Vertex, Vertex, Vertex, Vertex]:
        """
        Create vertices on all four corners of the blade SS using the first
        and final points on the SS splines at hub and tip.
        """

        def _blade_surface_point(
            pt_name: Literal["LE_at_hub", "TE_at_hub", "LE_at_tip", "TE_at_tip"],
        ) -> Vertex:
            blade_surfs = self.brep_params["splines"]["blade_surfs"]
            pointers = {
                "LE_at_hub": ["0.0", 0],
                "TE_at_hub": ["0.0", -1],
                "LE_at_tip": ["1.0", 0],
                "TE_at_tip": ["1.0", -1],
            }
            span_frac = pointers[pt_name][0]
            pt_idx = pointers[pt_name][1]

            pt = []
            for spline in blade_surfs[span_frac]["SS"]:
                pt.append(spline[pt_idx] * self.scale)
            vertex = Vertex(pt[0], pt[1], pt[2])
            vertex.label = pt_name
            return vertex

        # Vertices
        LE_at_hub = _blade_surface_point("LE_at_hub")
        TE_at_hub = _blade_surface_point("TE_at_hub")
        LE_at_tip = _blade_surface_point("LE_at_tip")
        TE_at_tip = _blade_surface_point("TE_at_tip")

        return LE_at_hub, TE_at_hub, LE_at_tip, TE_at_tip

    def inlet_domain_faces(self) -> None:
        """
        Using the inlet domain streamlines to construct the passage faces.

        If tip clearance is specified use end wall edges to create shroud faces.
        """
        inlet_dmain = self.faces["inlet_dmain"]

        inlet_face = self._get_face_from_streamlines("inlet_dmain", 1)
        outlet_face = self._get_face_from_streamlines("inlet_dmain", 0)
        inlet_face.label = "inlet_face"
        outlet_face.label = "outlet_face"
        inlet_dmain["inlet_face"] = inlet_face
        inlet_dmain["outlet_face"] = outlet_face

        if self.tip_clrance:
            arcs_shroud_wall = self._get_leading_trailing_arcs("inlet_shroud_wall")
            arcs_tip_surf = self._get_leading_trailing_arcs("inlet_tip_surf")

            shroud_inlet_face = Shell.make_loft(
                [Wire(arcs_tip_surf[0]), Wire(arcs_shroud_wall[0])], ruled=True
            )
            shroud_outlet_face = Shell.make_loft(
                [Wire(arcs_tip_surf[1]), Wire(arcs_shroud_wall[1])], ruled=True
            )
            shroud_inlet_face.label = "shroud_inlet_face"
            shroud_outlet_face.label = "shroud_outlet_face"
            inlet_dmain["shroud_inlet_face"] = shroud_inlet_face
            inlet_dmain["shroud_outlet_face"] = shroud_outlet_face

    def outlet_domain_faces(self) -> None:
        """
        Using the outlet domain streamlines to construct the faces.

        If tip clearance is specified use end wall edges to created shroud faces.
        """
        outlet_dmain = self.faces["outlet_dmain"]

        inlet_face = self._get_face_from_streamlines("outlet_dmain", 0)
        outlet_face = self._get_face_from_streamlines("outlet_dmain", 1)
        inlet_face.label = "inlet_face"
        outlet_face.label = "outlet_face"
        outlet_dmain["inlet_face"] = inlet_face
        outlet_dmain["outlet_face"] = outlet_face

        if self.tip_clrance:
            arcs_tip_surf = self._get_leading_trailing_arcs("outlet_tip_surf")
            arcs_shroud_wall = self._get_leading_trailing_arcs("outlet_shroud_wall")

            shroud_inlet_face = Shell.make_loft(
                [Wire(arcs_tip_surf[0]), Wire(arcs_shroud_wall[0])], ruled=True
            )
            shroud_outlet_face = Shell.make_loft(
                [Wire(arcs_tip_surf[1]), Wire(arcs_shroud_wall[1])], ruled=True
            )
            shroud_inlet_face.label = "shroud_inlet_face"
            shroud_outlet_face.label = "shroud_outlet_face"
            outlet_dmain["shroud_inlet_face"] = shroud_inlet_face
            outlet_dmain["shroud_outlet_face"] = shroud_outlet_face

    def _get_face_from_streamlines(
        self, dmain: Literal["inlet_dmain", "outlet_dmain"], idx: Literal[0, 1]
    ) -> Shell:
        """
        Create a spline from every first/final points on the streamlines, then
        revolve it around the Z-axis to get the surface.

        Parameters
        ----------
        dmain:  Decides whether to get the streamlines from inlet/outlet domain.
        idx:    Extract the first/final points on the streamline.
        """
        dmain = self.brep_params["splines"]["stlines"][dmain]

        pts = []
        for stline in dmain:
            # stline[0] is only for extracting the values in the 1x1 list
            pts_list = self._convert_to_point_list(stline[0])
            pts.append(Spline(*pts_list) @ idx)
        spline = Spline(*pts)
        return self._get_surface_revolved_spline_both_sides(spline)

    def periodic_faces(self):
        """
        Create all periodic faces of the single blade passage by first creating
        all periodic faces one side, then rotate the copy of those faces around
        the Z-axis for the other side.
        """
        # All periodic faces on one side
        faces = [
            self._get_periodic_face("inlet_dmain", "main_passage"),
            self._get_periodic_face("blade_pass_dmain", "main_passage"),
            self._get_periodic_face("outlet_dmain", "main_passage"),
        ]

        labels = [
            "inlet_dmain_periodic_face",
            "blade_dmain_periodic_face",
            "outlet_dmain_periodic_face",
        ]

        if self.tip_clrance:
            faces.extend(
                [
                    self._get_periodic_face("inlet_dmain", "shroud_passage"),
                    self._get_periodic_face("blade_pass_dmain", "shroud_passage"),
                    self._get_periodic_face("outlet_dmain", "shroud_passage"),
                ]
            )
            labels.extend(
                [
                    "shroud_inlet_dmain_periodic_face",
                    "shroud_blade_dmain_periodic_face",
                    "shroud_outlet_dmain_periodic_face",
                ]
            )

        if len(faces) != len(labels):
            raise ValueError(
                "The list of periodic faces does not match the "
                "resolution of the list of labels"
            )

        for i in range(len(faces)):
            periodic_faces = self.faces["periodic_faces"]
            d_theta = self.d_periodic * 2

            # Periodic faces are the same on both sides
            face1 = faces[i]
            face2 = self._rotate_surface_copy(surf=face1, rad=d_theta)

            face1.label = f"{labels[i]}_1"
            face2.label = f"{labels[i]}_2"

            periodic_faces.update({f"{labels[i]}_1": face1})
            periodic_faces.update({f"{labels[i]}_2": face2})

    def _get_periodic_face(
        self,
        dmain: Literal["inlet_dmain", "blade_pass_dmain", "outlet_dmain"],
        sect: Literal["main_passage", "shroud_passage"],
    ) -> Face:
        """
        Retrieves all four the edges from relevant created surfaces that would
        surround the face, and from the edges, create the face by lofting.

        Parameters
        ----------
        dmain: Select the domain which the periodic face is in.
        sect:  Select the passage which the periodic face is in.
        """

        def _get_edge_from_wall(end_wall):
            """
            Find the two vertices at the start and end of the surface edge
            by matching labels.

            Only applicable for end walls.
            """
            surf = end_wall["surf"]

            vertices = []
            for vertex in end_wall["vertices"]:
                # One side only
                if vertex.label in ("corner_inlet_1", "corner_outlet_1"):
                    vertices.append(vertex)

            return self._get_edge(surf, vertices[0], vertices[1])

        def _get_shroud_labels(dmain):
            if dmain == "blade_pass_dmain":
                dmain1 = "inlet_dmain"
                dmain2 = "outlet_dmain"
                face1 = "shroud_outlet_face"
                face2 = "shroud_inlet_face"
            else:
                dmain1 = dmain
                dmain2 = dmain
                face1 = "shroud_inlet_face"
                face2 = "shroud_outlet_face"

            return dmain1, dmain2, face1, face2

        def _get_labels(dmain):
            if dmain == "blade_pass_dmain":
                dmain1 = "inlet_dmain"
                dmain2 = "outlet_dmain"
                face1 = "outlet_face"
                face2 = "inlet_face"
            else:
                dmain1 = dmain
                dmain2 = dmain
                face1 = "inlet_face"
                face2 = "outlet_face"

            return dmain1, dmain2, face1, face2

        labels = self._get_domain_walls_labels(dmain)

        if len(labels) == 3:
            # Tip clearance is specified
            hub_wall_label, tip_surf_label, shroud_wall_label = labels
            hub_wall = self.faces["end_walls"][hub_wall_label]
            tip_surf = self.faces["end_walls"][tip_surf_label]
            shroud_wall = self.faces["end_walls"][shroud_wall_label]

            if sect == "shroud_passage":
                dmain1, dmain2, face1, face2 = _get_shroud_labels(dmain)
                edge1 = _get_edge_from_wall(tip_surf)
                edge3 = _get_edge_from_wall(shroud_wall)

            else:
                dmain1, dmain2, face1, face2 = _get_labels(dmain)
                edge1 = _get_edge_from_wall(hub_wall)
                edge3 = _get_edge_from_wall(tip_surf)

        else:
            # Tip clearance is NOT specified
            hub_wall_label, shroud_wall_label = labels
            hub_wall = self.faces["end_walls"][hub_wall_label]
            shroud_wall = self.faces["end_walls"][shroud_wall_label]

            dmain1, dmain2, face1, face2 = _get_labels(dmain)
            edge1 = _get_edge_from_wall(hub_wall)
            edge3 = _get_edge_from_wall(shroud_wall)

        edge2 = self._get_face_edge(dmain1, face1)
        edge4 = self._get_face_edge(dmain2, face2)

        return Face.make_surface([edge1, edge2, edge3, edge4])

    def _get_domain_walls_labels(
        self, dmain: Literal["inlet_dmain", "blade_pass_dmain", "outlet_dmain"]
    ) -> tuple[str, str, str] | tuple[str, str]:
        """Point to the correct end wall labels."""
        dmain_pointer = {
            "inlet_dmain": [
                "inlet_hub_wall",
                "inlet_tip_surf",
                "inlet_shroud_wall",
            ],
            "blade_pass_dmain": [
                "hub_wall",
                "tip_surf",
                "shroud_wall",
            ],
            "outlet_dmain": [
                "outlet_hub_wall",
                "outlet_tip_surf",
                "outlet_shroud_wall",
            ],
        }
        dmain_strs = dmain_pointer[dmain]

        if self.tip_clrance:
            return dmain_strs[0], dmain_strs[1], dmain_strs[2]
        return dmain_strs[0], dmain_strs[2]

    def _get_face_edge(
        self,
        dmain: Literal["inlet_dmain", "outlet_dmain"],
        face: Literal[
            "inlet_face", "outlet_face", "shroud_inlet_face", "shroud_outlet_face"
        ],
    ):
        """
        From the two end wall surrounding the inlet/outlet face, retrieve a vertex
        per end wall to get the edge of the face.

        Parameters
        ----------
        dmain: Select the domain which the edge is in.
        face:  Select the inlet/outlet face which the edge is in.
        """
        labels = self._get_domain_walls_labels(dmain)
        if len(labels) == 3:
            hub_wall, tip_surf, shroud_wall = labels
            label_pointer = {
                "inlet_face": [hub_wall, tip_surf, "corner_inlet_1"],
                "outlet_face": [hub_wall, tip_surf, "corner_outlet_1"],
                "shroud_inlet_face": [tip_surf, shroud_wall, "corner_inlet_1"],
                "shroud_outlet_face": [tip_surf, shroud_wall, "corner_outlet_1"],
            }
        else:
            hub_wall, shroud_wall = labels
            label_pointer = {
                "inlet_face": [hub_wall, shroud_wall, "corner_inlet_1"],
                "outlet_face": [hub_wall, shroud_wall, "corner_outlet_1"],
            }

        labels = label_pointer[face]
        surf1 = labels[0]
        surf2 = labels[1]
        vertex_label: EndWallCornerLabel = labels[2]

        def _get_vertex_from_end_wall(surf: str, vertex_label: EndWallCornerLabel):
            """Retrieve the created vertex on a surface."""
            end_wall = self.faces["end_walls"][surf]

            for vertex in end_wall["vertices"]:
                if vertex.label == vertex_label:
                    return vertex

        return self._get_edge(
            self.faces[dmain][face],
            _get_vertex_from_end_wall(surf1, vertex_label),
            _get_vertex_from_end_wall(surf2, vertex_label),
        )

    def _get_surface_revolved_spline_both_sides(
        self, spline: Spline, rad: float | None = None, axis=Axis.Z
    ) -> Shell:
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

    def _get_leading_trailing_arcs(self, surf_name: str) -> tuple[Edge, Edge]:
        end_walls = self.faces["end_walls"]
        vertices = end_walls[surf_name]["vertices"]
        surf = end_walls[surf_name]["surf"]

        arc_leading = self._get_edge(surf, vertices[0], vertices[2])
        arc_trailing = self._get_edge(surf, vertices[1], vertices[3])
        return arc_leading, arc_trailing

    def _get_edge(
        self, surf: Shell, vertex1: Vertex, vertex2: Vertex, toler: float = 1e-6
    ) -> Edge:
        """
        Get surface edge that starts and ends from the two given
        reference vertices within a set tolerance.

        Parameters
        ----------
        surf:    Target surface.
        vertex1: Reference vertex point.
        vertex2: Reference vertex point.
        toler:   Set tolerance as the reference vertices might not be
                 located exactly on the edge.
        """
        # Convert vertex to point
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

    def _create_surface(self, splines: list[Spline]) -> Shell:
        """Create a surface across all provided splines."""
        wires = []
        for spline in splines:
            wire = Wire(spline)
            wires.append(wire)

        return Shell.make_loft(wires, ruled=False)

    def shroud_inlet_domain_solid(self):
        """
        Create the inlet domain and its shroud domain as a solid
        using the relevant faces.
        """
        if not self.tip_clrance:
            return

        end_walls = self.faces["end_walls"]
        inlet_dmain = self.faces["inlet_dmain"]
        periodic_faces = self.faces["periodic_faces"]

        # Shroud passage
        shroud = [
            end_walls["inlet_tip_surf"]["surf"].faces(),
            end_walls["inlet_shroud_wall"]["surf"].faces(),
            inlet_dmain["shroud_inlet_face"].faces(),
            inlet_dmain["shroud_outlet_face"].faces(),
            periodic_faces["shroud_inlet_dmain_periodic_face_1"].faces(),
            periodic_faces["shroud_inlet_dmain_periodic_face_2"].faces(),
        ]
        shroud_faces = [face for s in shroud for face in s.faces()]
        shroud_shell = Shell(shroud_faces)
        self.solids["shroud_inlet_dmain"] = Solid(
            shroud_shell, label="shroud_inlet_dmain"
        )

    def shroud_outlet_domain_solid(self):
        """
        Create the outlet domain and its shroud domain as a solid
        using the relevant faces.
        """
        if not self.tip_clrance:
            return

        end_walls = self.faces["end_walls"]
        inlet_dmain = self.faces["outlet_dmain"]
        periodic_faces = self.faces["periodic_faces"]

        # Shroud passage
        shroud = [
            end_walls["outlet_tip_surf"]["surf"].faces(),
            end_walls["outlet_shroud_wall"]["surf"].faces(),
            inlet_dmain["shroud_inlet_face"].faces(),
            inlet_dmain["shroud_outlet_face"].faces(),
            periodic_faces["shroud_outlet_dmain_periodic_face_1"].faces(),
            periodic_faces["shroud_outlet_dmain_periodic_face_2"].faces(),
        ]
        shroud_faces = [face for s in shroud for face in s.faces()]
        shroud_shell = Shell(shroud_faces)
        self.solids["shroud_outlet_dmain"] = Solid(
            shroud_shell, label="shroud_outlet_dmain"
        )

    def shroud_blade_passage_domain_solid(self):
        """
        Create the blade passage domain shroud domain as a solid
        using the relevant faces.
        """
        if not self.tip_clrance:
            return

        end_walls = self.faces["end_walls"]
        inlet_dmain = self.faces["inlet_dmain"]
        outlet_dmain = self.faces["outlet_dmain"]
        periodic_faces = self.faces["periodic_faces"]

        shroud = [
            end_walls["tip_surf"]["surf"].faces(),
            end_walls["shroud_wall"]["surf"].faces(),
            inlet_dmain["shroud_outlet_face"].faces(),
            outlet_dmain["shroud_inlet_face"].faces(),
            periodic_faces["shroud_blade_dmain_periodic_face_1"].faces(),
            periodic_faces["shroud_blade_dmain_periodic_face_2"].faces(),
        ]
        shroud_faces = [face for s in shroud for face in s.faces()]
        shroud_shell = Shell(shroud_faces)
        self.solids["shroud_blade_pass_dmain"] = Solid(
            shroud_shell, label="shroud_blade_pass_dmain"
        )

    def blade_solid(
        self,
        hub_extend: float = 0.0,
        tip_extend: float = 0.0,
    ) -> Solid | None:
        """
        Create the blade as a solid. As the hub/tip blade profiles sits exactly
        on the end walls, the customisable hub/tip extension allows trimming
        out the left over surfaces. The extension is determined as a fraction
        of 'extension length / distance between the span profiles'.

        Using extension will only create a temporary solid for CUTTING ONLY.

        Parameters
        ----------
        hub_extend: Extend the blade solid spanwise from hub.
        tip_extend: Extend the blade solid spanwise from tip.
        """

        def _blade_profile(sect):
            SS_spline = Spline(*self._convert_to_point_list(sect["SS"]))
            PS_spline = Spline(*self._convert_to_point_list(sect["PS"]))
            return Wire([SS_spline, PS_spline])

        def _extend_profile(blade_profile, wall_profile, extend: float):
            SS_blade, SS_wall = blade_profile["SS"], wall_profile["SS"]
            x_blade, y_blade, z_blade = SS_blade
            x_wall, y_wall, z_wall = SS_wall
            x_SS = x_blade + extend * (x_blade - x_wall)
            y_SS = y_blade + extend * (y_blade - y_wall)
            z_SS = z_blade + extend * (z_blade - z_wall)

            PS_blade, PS_wall = blade_profile["PS"], wall_profile["PS"]
            x_blade, y_blade, z_blade = PS_blade
            x_wall, y_wall, z_wall = PS_wall
            x_PS = x_blade + extend * (x_blade - x_wall)
            y_PS = y_blade + extend * (y_blade - y_wall)
            z_PS = z_blade + extend * (z_blade - z_wall)

            return {"SS": (x_SS, y_SS, z_SS), "PS": (x_PS, y_PS, z_PS)}

        splines = self.brep_params["splines"]["blade_surfs"]
        sects = list(splines.values())

        if hub_extend:
            hub_sect = _extend_profile(sects[0], sects[1], hub_extend)
            sects.insert(0, hub_sect)

        if tip_extend:
            tip_sect = _extend_profile(sects[-1], sects[-2], tip_extend)
            sects.append(tip_sect)

        blade_splines = self.brep_params["splines"]["blade_surfs"]
        outlines = [_blade_profile(sect) for sect in sects]
        sides = Shell.make_loft(outlines, ruled=False).faces()
        caps = [Face.make_surface(outlines[0]), Face.make_surface(outlines[-1])]
        shell = Shell([*sides, *caps])
        solid = Solid(shell, label="blade")

        # Only store to 'self.solids' when no extension is
        # applied (actual blade geometry).
        if hub_extend or tip_extend:
            return solid
        self.solids["blade"] = solid

    def main_passage_domain_solid(self):
        """
        Create the blade passage domain as a solid using the relevant faces and
        cut off the blade solid to left out only the passage volume. The main
        passage domain includes the inlet domain, blade passage domain and outlet
        domain. Note that all shroud passages are NOT included.
        """
        # Tip surfaces does not exist if tip clearance is not set,
        # it will be replaced by shroud surfaces.
        get_shroud_surfs = True if not self.tip_clrance else False

        sources = self._get_created_faces(
            get_blade_surfs=False,
            get_inlet_outlet_dmain=True,
            get_tip_surfs=True,
            get_shroud_surfs=get_shroud_surfs,
            get_periodic=True,
        )

        faces = [face for s in sources for face in s.faces()]
        shell = Shell(faces)
        solid = Solid(shell)
        blade_pass_solid = solid - self.blade_solid(hub_extend=0.1, tip_extend=0.1)

        blade_pass_solid.label = "blade_pass_dmain"
        self.solids["blade_pass_dmain"] = blade_pass_solid

    def group_all_faces(
        self,
        get_blade_surfs: bool,
        get_inlet_outlet_dmain: bool,
        get_tip_surfs: bool,
        get_shroud_surfs: bool,
        get_periodic: bool,
    ) -> Compound:
        """Combine created faces."""
        sources = self._get_created_faces(
            get_blade_surfs=get_blade_surfs,
            get_inlet_outlet_dmain=get_inlet_outlet_dmain,
            get_tip_surfs=get_tip_surfs,
            get_shroud_surfs=get_shroud_surfs,
            get_periodic=get_periodic,
        )

        faces = [face for s in sources for face in s.faces()]
        return Compound(children=faces, label="periodic_passage")

    def _get_created_faces(
        self,
        get_blade_surfs: bool,
        get_inlet_outlet_dmain: bool,
        get_tip_surfs: bool,
        get_shroud_surfs: bool,
        get_periodic: bool,
    ):
        sources = []

        if get_blade_surfs:
            blade_surfs = self.faces["blade_surfs"]
            sources.extend(
                [
                    blade_surfs["SS"].faces(),
                    blade_surfs["PS"].faces(),
                ]
            )

        if get_inlet_outlet_dmain:
            inlet_dmain = self.faces["inlet_dmain"]
            outlet_dmain = self.faces["outlet_dmain"]
            sources.extend(
                [
                    inlet_dmain["inlet_face"].faces(),
                    outlet_dmain["outlet_face"].faces(),
                ]
            )

        if get_periodic:
            periodic_faces = self.faces["periodic_faces"]
            sources.extend(
                [
                    periodic_faces["inlet_dmain_periodic_face_1"].faces(),
                    periodic_faces["inlet_dmain_periodic_face_2"].faces(),
                    periodic_faces["blade_dmain_periodic_face_1"].faces(),
                    periodic_faces["blade_dmain_periodic_face_2"].faces(),
                    periodic_faces["outlet_dmain_periodic_face_1"].faces(),
                    periodic_faces["outlet_dmain_periodic_face_2"].faces(),
                ]
            )

        end_walls = self.faces["end_walls"]
        if self.tip_clrance:
            sources.extend(
                [
                    end_walls["hub_wall"]["surf"].faces(),
                    end_walls["inlet_hub_wall"]["surf"].faces(),
                    end_walls["outlet_hub_wall"]["surf"].faces(),
                ]
            )
            if get_tip_surfs:
                sources.extend(
                    [
                        end_walls["inlet_tip_surf"]["surf"].faces(),
                        end_walls["tip_surf"]["surf"].faces(),
                        end_walls["outlet_tip_surf"]["surf"].faces(),
                    ]
                )
            if get_shroud_surfs:
                sources.extend(
                    [
                        end_walls["inlet_shroud_wall"]["surf"].faces(),
                        end_walls["shroud_wall"]["surf"].faces(),
                        end_walls["outlet_shroud_wall"]["surf"].faces(),
                    ]
                )
        else:
            sources.extend(
                [
                    end_walls["hub_wall"]["surf"].faces(),
                    end_walls["inlet_hub_wall"]["surf"].faces(),
                    end_walls["outlet_hub_wall"]["surf"].faces(),
                ]
            )
            if get_shroud_surfs:
                sources.extend(
                    [
                        end_walls["inlet_shroud_wall"]["surf"].faces(),
                        end_walls["shroud_wall"]["surf"].faces(),
                        end_walls["outlet_shroud_wall"]["surf"].faces(),
                    ]
                )

        return sources

    def group_all_solids(self) -> Compound:
        """Combine created solids for the periodic passage."""
        groups = []
        for label, vals in self.solids.items():
            if not vals:
                continue
            groups.append(vals)
        return Compound(children=groups, label="periodic_passage")

    def full_impeller_surfaces(self, n_blades: int, periodic_passage: Compound):
        pitch = np.radians(360 / n_blades)

        copies = []
        for n in range(n_blades):
            for s in periodic_passage:
                c = copy.copy(s).rotate(Axis.Z, n * pitch)
                copies.append(self._rotate_surface_copy(surf=s, rad=n * pitch))
        return Compound(children=copies, label="full_impeller")

    def preview_component(self, groups: Compound, toler: float = 0.001):
        import pyvista as pv

        vertices, triangles = groups.tessellate(tolerance=toler)

        pts = np.array([(v.X, v.Y, v.Z) for v in vertices], dtype=float)
        faces = np.hstack([[3, i, j, k] for i, j, k in triangles]).astype(np.int64)
        mesh = pv.PolyData(pts, faces)

        plotter = pv.Plotter()
        plotter.add_mesh(mesh)
        plotter.show()

    def export_for_mesh(
        self,
        file_name: str | None = None,
        hooks: Hooks | None = None,
    ):
        """
        Export the periodic passage as STEP format that is ready for meshing by
        fusing all domain (except the blade component) as a single solid.
        """
        if not file_name:
            file_name = "single_passage.step"
        solids = self._get_valid_solids(hooks=hooks)
        fused = self._fuse_single_passage_solids(solids, hooks=hooks)

        # Export
        export_step(fused, file_name)
        if hooks and hooks.on_stat_change:
            hooks.on_stat_change(
                f"Single passage domain has been exported as STEP format: '{file_name}'\n"
            )

    def _get_valid_solids(self, hooks: Hooks | None = None) -> list[Solid | None]:
        if hooks and hooks.on_loading:
            hooks.on_loading("Validating solids")

        solids = []
        for label, solid in self.solids.items():
            if label == "blade":  # Skip blade solid
                continue
            if hooks and hooks.on_stat_change:
                state = "Valid" if solid.is_valid else "Invalid"
                hooks.on_stat_change(f"{" "*4}{label}: {state}")
            solids.append(solid)

        if hooks and hooks.on_stat_change:
            hooks.on_stat_change("")

        return solids

    def _fuse_single_passage_solids(
        self, solids: list[Solid], hooks: Hooks | None = None
    ) -> Solid:
        if hooks and hooks.on_loading:
            hooks.on_loading("Fusing all passage solids as one")
        fused = solids[0].fuse(*solids[1:])
        fused.label = "periodic_passage"
        if hooks and hooks.on_stat_change:
            hooks.on_stat_change(f"{" "*4}Done.\n")
        return fused

    def _rotate_surface_copy(self, surf, rad):
        """Copy and rotate a surface around the Z-axis with a specified angle."""
        return copy.copy(surf).rotate(Axis.Z, np.degrees(rad))
