from build123d import Compound
import numpy as np
import pyvista as pv

from src.constants.themes import Light_THEME, DARK_THEME


class PreviewComponent:
    def __init__(self, dark_mode: bool = True, show_edges: bool = True):
        self._set_theme(dark_mode=dark_mode, show_edges=show_edges)

    def _set_theme(self, dark_mode: bool, show_edges: bool):
        """All global theme for PyVista stores here."""
        theme = DARK_THEME if dark_mode else Light_THEME
        pv.set_plot_theme("dark") if DARK_THEME else None

        # Camera
        pv.global_theme.camera.position = [
            -223.62159375702714,
            38.87456378490008,
            -401.5372312655033,
        ]
        pv.global_theme.camera.viewup = [
            0.1004388911612023,
            0.9941839091356429,
            0.03886365857816205,
        ]

        pv.global_theme.font.color = theme["axis"]
        pv.global_theme.background = theme["bg_primary"]
        pv.global_theme.color = theme["bg_surface"]
        pv.global_theme.edge_color = theme["fg_primary"]
        pv.global_theme.line_width = 1.0

        # Axis
        pv.global_theme.axes.x_color = theme["axis"]
        pv.global_theme.axes.y_color = theme["axis"]
        pv.global_theme.axes.z_color = theme["axis"]

    def preview_geometries(
        self, groups: Compound, show_edges: bool, toler: float = 0.1
    ):
        """Preview geometries in 'groups' by creating a estimate mesh."""
        vertices, triangles = groups.tessellate(tolerance=toler)

        # Create mesh
        pts = np.array([(v.X, v.Y, v.Z) for v in vertices], dtype=float)
        faces = np.hstack([[3, i, j, k] for i, j, k in triangles]).astype(np.int64)
        mesh = pv.PolyData(pts, faces)

        plotter = pv.Plotter()
        plotter.add_mesh(mesh, show_edges=show_edges)
        plotter.add_axes(viewport=(0.8, 0.0, 1.0, 0.2))

        plotter.show()
        # print(plotter.camera_position)
