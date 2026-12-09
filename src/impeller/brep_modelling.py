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
)
from ocp_viewer import show
from typing import Literal
import numpy as np
import copy

from src.helpers import CoordinateConverter
from src.helpers.constants import (
    BREPParams,
    Coords3D,
    EndWallCornerLabel,
    ImpBdaryDmainDict,
    ImpDesignVals,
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
    scale:           Scaling factor for component.

    Attributes
    ----------
    self.imp_design_vals:  Dictionary containing data values at every calculated span fraction.
    self.d_periodic:       Theta value from the camber to periodic boundary (rad).
    self.scale:            Scaling factor for the component.
    self.brep_params:      Dictionary containing data values required for BREP construction.
    self.periodic_passage: Dictionary containing created BREP components of a single passage.
    """

    def __init__(
        self,
        imp_design_vals: ImpDesignVals,
        d_periodic: float,
        theta_direct: RotationDirect,
        scale: float = 1000,
    ):
        self.imp_design_vals = imp_design_vals
        self.d_periodic = d_periodic
        self.theta_direct: RotationDirect = theta_direct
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
            "periodic_faces": {},
        }

    def load_splines(
        self,
        blade_vals: ImpellerBladeDict,
        blade_pass_dmain_vals: ImpBdaryDmainDict,
        inlet_dmain_vals: ImpBdaryDmainDict,
        outlet_dmain_vals: ImpBdaryDmainDict,
        inlet_dmain_stlines: ImpStreamlinesDict,
        outlet_dmain_stlines: ImpStreamlinesDict,
    ) -> None:
        """
        Convert coordinates of all splines that are necessary for the
        construction of the comonent from cylindrical to Cartesian
        and write it to self.brep_params.
        """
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
        blade_vals: ImpellerBladeDict,
        blade_pass_dmain_vals: ImpBdaryDmainDict,
    ) -> None:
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
                theta=self.theta_direct * blade_vals["0"]["camber"],
            )
        )
        end_walls["tip_camber"] = (
            CoordinateConverter.cylindrical_to_cartesian_coordinates(
                x=blade_vals["1"]["x_arr"],
                r=blade_vals["1"]["r_arr"],
                theta=self.theta_direct * blade_vals["1"]["camber"],
            )
        )
        end_walls["shroud_camber"] = (
            CoordinateConverter.cylindrical_to_cartesian_coordinates(
                x=blade_pass_dmain_vals["shroud_wall"]["x_arr"],
                r=blade_pass_dmain_vals["shroud_wall"]["r_arr"],
                theta=self.theta_direct * blade_vals["1"]["camber"],
            )
        )

    def _inlet_domain_end_wall_splines(
        self, inlet_dmain_vals: ImpBdaryDmainDict
    ) -> None:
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
        end_walls["inlet_tip_mid_sect"] = (
            CoordinateConverter.cylindrical_to_cartesian_coordinates(
                x=inlet_dmain_vals["tip_surf"]["x_arr"],
                r=inlet_dmain_vals["tip_surf"]["r_arr"],
                theta=self.theta_direct * inlet_dmain_vals["tip_surf"]["mid_pt_arr"],
            )
        )
        end_walls["inlet_shroud_mid_sect"] = (
            CoordinateConverter.cylindrical_to_cartesian_coordinates(
                x=inlet_dmain_vals["shroud_wall"]["x_arr"],
                r=inlet_dmain_vals["shroud_wall"]["r_arr"],
                theta=self.theta_direct * inlet_dmain_vals["shroud_wall"]["mid_pt_arr"],
            )
        )

    def _outlet_domain_end_wall_splines(
        self, outlet_dmain_vals: ImpBdaryDmainDict
    ) -> None:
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
        end_walls["outlet_tip_mid_sect"] = (
            CoordinateConverter.cylindrical_to_cartesian_coordinates(
                x=outlet_dmain_vals["tip_surf"]["x_arr"],
                r=outlet_dmain_vals["tip_surf"]["r_arr"],
                theta=self.theta_direct * outlet_dmain_vals["tip_surf"]["mid_pt_arr"],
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

    def _inlet_domain_streamlines(
        self, inlet_dmain_stlines: ImpStreamlinesDict
    ) -> None:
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

    def _outlet_domain_streamlines(
        self, outlet_dmain_stlines: ImpStreamlinesDict
    ) -> None:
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

    def end_wall_surfaces(self) -> None:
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

        self._trim_hub_wall()

    def _end_wall(self, surf_name: str, spline_coords: Coords3D) -> None:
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

    def _trim_hub_wall(self) -> None:
        """
        Create a temporary blade profile at hub and use it to trim out the
        surface that is overlapped with it on the hub wall.
        """
        hub_wall = self.periodic_passage["end_walls"]["hub_wall"]
        surf = hub_wall["surf"]

        for key, value in self.imp_design_vals.items():
            if key != "0":
                continue

            # Temporary blade profile at hub for cutting
            SS = CoordinateConverter.cylindrical_to_cartesian_coordinates(
                x=self.imp_design_vals[key]["x_arr"],
                r=self.imp_design_vals[key]["r_arr"],
                theta=self.theta_direct * self.imp_design_vals[key]["SS"],
            )
            PS = CoordinateConverter.cylindrical_to_cartesian_coordinates(
                x=self.imp_design_vals[key]["x_arr"],
                r=self.imp_design_vals[key]["r_arr"],
                theta=self.theta_direct * self.imp_design_vals[key]["PS"],
            )
            SS_pts_list = self._convert_to_point_list(SS)
            PS_pts_list = self._convert_to_point_list(PS)
            SS_spline = Spline(SS_pts_list)
            PS_spline = Spline(PS_pts_list)
            blade_profile = self._create_surface(splines=[SS_spline, PS_spline])

            # Cutter
            footprint = blade_profile.faces()[0]
            mid = footprint.center()
            radial = Vector(mid.X, mid.Y, 0).normalized()
            axial = Vector(0, 0, 1)
            direct = (radial-axial).normalized() * 1  # 1mm for both directions
            cutter = Solid.extrude(Pos(-direct / 2) * footprint, direct)

            # Update surface
            trimmed = hub_wall["surf"] - cutter
            trimmed.label = "hub_wall"
            hub_wall["surf"] = trimmed

        return

    def blade_surfaces(self) -> None:
        """Create blade's SS and PS and label it's corners for reference."""
        SS, PS = self._blade_SS_PS()
        LE_at_hub, TE_at_hub, LE_at_tip, TE_at_tip = self._blade_SS_corners()

        self.periodic_passage["blade_surfs"] = {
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
                "LE_at_hub": ["0", 0],
                "TE_at_hub": ["0", -1],
                "LE_at_tip": ["1", 0],
                "TE_at_tip": ["1", -1],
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
        Using the inlet domain streamlines to construct the passage faces,
        and use end wall edges for the shroud faces.
        """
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

        inlet_dmain = self.periodic_passage["inlet_dmain"]
        inlet_dmain["inlet_face"] = inlet_face
        inlet_dmain["outlet_face"] = outlet_face
        inlet_dmain["shroud_inlet_face"] = shroud_inlet_face
        inlet_dmain["shroud_outlet_face"] = shroud_outlet_face

    def outlet_domain_faces(self) -> None:
        """
        Using the outlet domain streamlines to construct the faces,
        and use the end wall edges for the shroud faces.
        """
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

        outlet_dmain = self.periodic_passage["outlet_dmain"]
        outlet_dmain["inlet_face"] = inlet_face
        outlet_dmain["outlet_face"] = outlet_face
        outlet_dmain["shroud_inlet_face"] = shroud_inlet_face
        outlet_dmain["shroud_outlet_face"] = shroud_outlet_face

    def _get_surface_from_streamlines(
        self, dmain: Literal["inlet_dmain", "outlet_dmain"], idx: Literal[0, 1]
    ) -> Shell:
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
            self._get_periodic_face("inlet_dmain", "shroud_passage"),
            self._get_periodic_face("blade_pass_dmain", "shroud_passage"),
            self._get_periodic_face("outlet_dmain", "shroud_passage"),
        ]

        labels = [
            "inlet_dmain_periodic_face",
            "blade_dmain_periodic_face",
            "outlet_dmain_periodic_face",
            "shroud_inlet_dmain_periodic_face",
            "shroud_blade_dmain_periodic_face",
            "shroud_outlet_dmain_periodic_face",
        ]

        if len(faces) != len(labels):
            raise ValueError(
                "The list of periodic faces does not match the "
                "resolution of the list of labels "
            )

        for i in range(len(faces)):
            periodic_faces = self.periodic_passage["periodic_faces"]
            d_theta = self.d_periodic * 2

            face1 = faces[i]
            face2 = self._rotate_surface_copy(surf=face1, rad=d_theta)
            face1.label = f"{labels[i]}_1"
            face2.label = f"{labels[i]}_2"

            # Store faces on both sides
            periodic_faces.update({f"{labels[i]}_1": face1})
            periodic_faces.update({f"{labels[i]}_2": face2})

    def _get_periodic_face(
        self,
        dmain: Literal["inlet_dmain", "blade_pass_dmain", "outlet_dmain"],
        sect: Literal["main_passage", "shroud_passage"],
    ) -> Face:
        """
        Retrieves all four the edges from relevant create surfaces that would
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

        # Retrieve created end walls in the selected domain
        hub_wall_label, tip_surf_label, shroud_wall_label = (
            self._get_domain_walls_labels(dmain)
        )
        hub_wall = self.periodic_passage["end_walls"][hub_wall_label]
        tip_surf = self.periodic_passage["end_walls"][tip_surf_label]
        shroud_wall = self.periodic_passage["end_walls"][shroud_wall_label]

        if dmain == "blade_pass_dmain":
            # 'blade_pass_dmain' does not have it's own inlet/outlet
            # faces, use inlet/outlet domain faces instead.
            dmain1 = "inlet_dmain"
            dmain2 = "outlet_dmain"
            if sect == "shroud_passage":
                face1 = "shroud_outlet_face"
                face2 = "shroud_inlet_face"
            else:
                face1 = "outlet_face"
                face2 = "inlet_face"
        else:
            dmain1 = dmain
            dmain2 = dmain
            if sect == "shroud_passage":
                face1 = "shroud_inlet_face"
                face2 = "shroud_outlet_face"
            else:
                face1 = "inlet_face"
                face2 = "outlet_face"

        # Get end walls edges
        if sect == "shroud_passage":
            edge1 = _get_edge_from_wall(tip_surf)
            edge3 = _get_edge_from_wall(shroud_wall)
        else:
            edge1 = _get_edge_from_wall(hub_wall)
            edge3 = _get_edge_from_wall(tip_surf)

        # Get face edges
        edge2 = self._get_face_edge(dmain1, face1)
        edge4 = self._get_face_edge(dmain2, face2)

        return Face.make_surface([edge1, edge2, edge3, edge4])

    def _get_domain_walls_labels(
        self, dmain: Literal["inlet_dmain", "blade_pass_dmain", "outlet_dmain"]
    ) -> tuple[str, str, str]:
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
        return dmain_strs[0], dmain_strs[1], dmain_strs[2]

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
        hub_wall, tip_surf, shroud_wall = self._get_domain_walls_labels(dmain)

        # Point to the correct label combinations
        label_pointer = {
            "inlet_face": [hub_wall, tip_surf, "corner_inlet_1"],
            "outlet_face": [hub_wall, tip_surf, "corner_outlet_1"],
            "shroud_inlet_face": [tip_surf, shroud_wall, "corner_inlet_1"],
            "shroud_outlet_face": [tip_surf, shroud_wall, "corner_outlet_1"],
        }
        labels = label_pointer[face]
        surf1 = labels[0]
        surf2 = labels[1]
        vertex_label: EndWallCornerLabel = labels[2]

        def _get_vertex_from_end_wall(surf: str, vertex_label: EndWallCornerLabel):
            """Retrieve the created vertex on a surface."""
            end_wall = self.periodic_passage["end_walls"][surf]

            for vertex in end_wall["vertices"]:
                if vertex.label == vertex_label:
                    return vertex

        return self._get_edge(
            self.periodic_passage[dmain][face],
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
        end_walls = self.periodic_passage["end_walls"]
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

    def assemble_periodic_passage(
        self,
        inlet_dmain_faces: bool = True,
        outlet_dmain_faces: bool = True,
        periodic_faces: bool = True,
    ) -> Compound:
        """Combine created component for the periodic passage."""
        groups = []

        groups.extend(self._get_end_walls())
        groups.append(self._get_blade_surfaces())

        if inlet_dmain_faces:
            groups.append(self._get_domain_faces("inlet_dmain"))

        if outlet_dmain_faces:
            groups.append(self._get_domain_faces("outlet_dmain"))

        if periodic_faces:
            groups.append(self._get_domain_periodic_faces())

        return Compound(children=groups, label="periodic_passage")

    def _get_end_walls(self) -> list[Compound]:
        groups = []
        for name, vals in self.periodic_passage["end_walls"].items():
            group = Compound(children=[vals["surf"], *vals["vertices"]], label=name)
            groups.append(group)
        return groups

    def _get_blade_surfaces(self) -> Compound:
        surfs = []
        for name, surf in self.periodic_passage["blade_surfs"].items():
            surfs.append(surf)
        return Compound(children=surfs, label="blade_surfs")

    def _get_domain_faces(
        self, dmain: Literal["inlet_dmain", "outlet_dmain"]
    ) -> Compound:
        faces = []
        for name, face in self.periodic_passage[dmain].items():
            faces.append(face)
        return Compound(children=faces, label=f"{dmain}_faces")

    def _get_domain_periodic_faces(self) -> Compound:
        faces = []
        for name, face in self.periodic_passage["periodic_faces"].items():
            faces.append(face)
        return Compound(children=faces, label=f"periodic_faces")

    def full_impeller_surfaces(self, n_blades: int, periodic_passage: list[Compound]):
        pitch = np.radians(360 / n_blades)
        copies = []
        for n in range(n_blades):
            for s in periodic_passage:
                c = copy.copy(s).rotate(Axis.Z, n * pitch)
                copies.append(self._rotate_surface_copy(surf=s, rad=n * pitch))
        return Compound(children=copies, label="full_impeller")

    def show_component(self, groups):
        show(groups)

    def export_component(self, components: list[Compound], file_name: str):
        export_step(components, file_name)

    def _rotate_surface_copy(self, surf, rad):
        """Copy and rotate a surface around the Z-axis with a specified angle."""
        return copy.copy(surf).rotate(Axis.Z, np.degrees(rad))
