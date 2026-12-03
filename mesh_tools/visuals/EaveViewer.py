#!/usr/bin/env python3
#
# (c) Crown copyright Met Office. All rights reserved.
# The file LICENCE, distributed with this code, contains details of the terms
# under which the code may be used.
# -----------------------------------------------------------------------------
# Some of the content of this file has been produced with the assistance of
# Met Office GitHub Copilot Business.
# - Met Office GitHub Copilot Business (GPT-6 Luna); PR: EaveMeshes (branch)
# -----------------------------------------------------------------------------
#
"""Display an LFRic UGRID cube-sphere mesh and its coloured, translucent eaves.

Provide the UGRID NetCDF file as the positional argument. GeoVista coastlines,
Natural Earth relief, graticules, and the cubed-sphere mesh and panel regions
can be toggled in the plot window. Coastlines and relief may require network
access the first time they are enabled. Use ``--no-coastlines`` or
``--no-natural-earth`` to hide either layer initially. Eave meshes are prepared
one at a time after the plot opens, and each panel control becomes available
when its mesh is ready. Actors are created only when enabled. Click an eave's
numbered label to toggle its edge highlight.
"""

import argparse
import math
import re
from pathlib import Path


PANEL_REGIONS = ("africa", "asia", "pacific", "americas", "arctic", "antarctic")
EAVE_DOMAIN_PATTERN = re.compile(r"(?P<cube>.+)-eave-(?P<panel>[1-6])_domain_extents")
EAVE_COLORS = {
    1: "#e41a1c",
    2: "#377eb8",
    3: "#4daf4a",
    4: "#984ea3",
    5: "#ff7f00",
    6: "#a65628",
}
EAVE_OPACITY = 0.45
GEOSTROPHIC_NORTH_POLE = (0.0, 90.0)
POLE_MARKER_ZLEVEL = 70
GRATICULE_ZLEVEL = 20
POLE_MARKER_SCALE = 0.75
UI_MARGIN_MM = 2.0


def create_parser():
    """Create the command-line parser."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "mesh_file",
        type=Path,
        help="path to the UGRID NetCDF file",
    )
    parser.add_argument(
        "--mesh-name",
        help="name of the mesh collection to plot when the file contains more "
        "than one",
    )
    parser.add_argument(
        "--panel",
        type=int,
        default=6,
        help="panel to emphasize with a thicker outline (default: 6)",
    )
    parser.add_argument(
        "--coastlines",
        action="store_true",
        help="show coastlines initially (the default)",
    )
    parser.add_argument(
        "--no-coastlines",
        dest="coastlines",
        action="store_false",
        help="hide coastlines initially",
    )
    parser.add_argument(
        "--natural-earth",
        action="store_true",
        help="show Natural Earth relief initially (the default)",
    )
    parser.add_argument(
        "--no-natural-earth",
        dest="natural_earth",
        action="store_false",
        help="hide Natural Earth relief initially",
    )
    parser.set_defaults(coastlines=True, natural_earth=True)
    return parser


def parse_args(argv=None):
    """Parse command-line options."""
    return create_parser().parse_args(argv)


def load_mesh_collection(mesh_file, mesh_name):
    """Load and select a mesh collection from an Iris-readable UGRID file."""
    from iris.mesh import load_meshes

    collections = load_meshes(str(mesh_file))

    names = list(collections)
    if not names:
        raise ValueError(f"No UGRID mesh collections found in {mesh_file}")

    if mesh_name is None:
        if len(names) != 1:
            available = ", ".join(str(name) for name in names)
            raise ValueError(
                f"File contains multiple mesh collections ({available}); "
                "select one with --mesh-name"
            )
        mesh_name = names[0]
    elif mesh_name not in collections:
        available = ", ".join(str(name) for name in names)
        raise ValueError(
            f"Mesh collection {mesh_name!r} not found; available: {available}"
        )

    meshes = collections[mesh_name]
    if len(meshes) == 0:
        raise ValueError(f"Mesh collection {mesh_name!r} is empty")
    return mesh_name, meshes


def separate_cube_and_eaves(meshes):
    """Identify the cubed-sphere mesh and its six panel eaves."""
    cube_meshes = []
    eaves = {}
    unrecognised = []

    for mesh in meshes:
        attributes = mesh.attributes
        domain_extents = str(attributes.get("domain_extents", ""))
        match = EAVE_DOMAIN_PATTERN.fullmatch(domain_extents)

        if match:
            panel_number = int(match.group("panel"))
            if panel_number in eaves:
                raise ValueError(f"More than one eave found for panel {panel_number}")
            eaves[panel_number] = mesh
        elif "maps_to" not in attributes and int(attributes.get("npanels", 0)) == 6:
            cube_meshes.append(mesh)
        else:
            unrecognised.append(domain_extents or "<unnamed mesh>")

    if len(cube_meshes) != 1:
        raise ValueError(
            "Expected one cubed-sphere mesh with six panels; "
            f"found {len(cube_meshes)}"
        )

    if unrecognised:
        raise ValueError(
            "Unrecognised meshes in collection: " + ", ".join(unrecognised)
        )

    cube_mesh = cube_meshes[0]
    cube_domain = re.fullmatch(
        r"(?P<cube>.+)_domain_extents",
        str(cube_mesh.attributes.get("domain_extents", "")),
    )
    if not cube_domain:
        raise ValueError("Cubed-sphere mesh has no recognisable domain_extents")

    cube_name = cube_domain.group("cube")
    for panel_number, eave in eaves.items():
        if eave.attributes.get("maps_to") != cube_name:
            raise ValueError(
                f"Eave for panel {panel_number} does not map to cubed sphere "
                f"{cube_name!r}"
            )

    missing_panels = sorted(set(range(1, 7)) - set(eaves))
    if missing_panels:
        raise ValueError(
            "Missing eave mesh for panel(s): "
            + ", ".join(str(panel) for panel in missing_panels)
        )

    return cube_mesh, eaves


def to_polydata(mesh, zlevel):
    """Convert an Iris UGRID mesh to GeoVista PolyData."""
    import geovista as gv

    nodes_on_face = mesh.face_node_connectivity
    longitude, latitude = mesh.node_coords
    return gv.Transform.from_unstructured(
        longitude.points,
        latitude.points,
        nodes_on_face.indices_by_location(),
        start_index=nodes_on_face.start_index,
        zlevel=zlevel,
    )


def surface_centre(polydata):
    """Return a representative point at the centre of a spherical mesh."""
    import numpy as np

    cell_centres = polydata.cell_centers().points
    if len(cell_centres) == 0:
        raise ValueError("Cannot place a label on an eave mesh with no cells")

    centre = cell_centres.mean(axis=0)
    distance = np.linalg.norm(centre)
    if distance == 0.0:
        raise ValueError("Cannot place a label at the centre of the sphere")

    radius = np.linalg.norm(polydata.points, axis=1).mean()
    return centre * radius / distance


def add_north_pole_markers(plotter, cube_mesh):
    """Mark the input cubed-sphere pole and fixed geostrophic pole."""
    import geovista as gv
    import numpy as np
    import pyvista as pv
    from vtkmodules.vtkPythonContext2D import vtkPythonItem
    from vtkmodules.vtkRenderingContext2D import (
        vtkBrush,
        vtkContextActor,
        vtkContextScene,
        vtkPen,
    )
    from vtkmodules.vtkRenderingCore import vtkTextRenderer

    try:
        cube_north_pole = np.asarray(
            cube_mesh.attributes["north_pole"],
            dtype=float,
        )
    except KeyError as error:
        raise ValueError(
            "Cubed-sphere mesh has no north_pole attribute"
        ) from error
    except (TypeError, ValueError) as error:
        raise ValueError(
            "Cubed-sphere north_pole attribute must contain longitude "
            "and latitude in degrees"
        ) from error

    if (
        cube_north_pole.shape != (2,)
        or not np.isfinite(cube_north_pole).all()
        or not -90.0 <= cube_north_pole[1] <= 90.0
    ):
        raise ValueError(
            "Cubed-sphere north_pole attribute must contain a valid "
            "longitude and latitude in degrees"
        )

    def create_pole_reference(longitude, latitude):
        reference = gv.Transform.from_points(
            np.asarray([longitude]),
            np.asarray([latitude]),
            zlevel=POLE_MARKER_ZLEVEL,
        )
        point = reference.points[0]
        direction = point / np.linalg.norm(point)
        return reference, point, direction

    def copy_geovista_metadata(marker, reference):
        for field in reference.field_data.keys():
            marker.field_data[field] = reference.field_data[field].copy()

    cube_reference, cube_point, cube_direction = create_pole_reference(
        *cube_north_pole
    )
    cone_height = 0.08 * POLE_MARKER_SCALE
    cone = pv.Cone(
        center=cube_point + cube_direction * cone_height / 2.0,
        direction=cube_direction,
        height=cone_height,
        radius=0.03 * POLE_MARKER_SCALE,
        resolution=24,
    )
    copy_geovista_metadata(cone, cube_reference)
    plotter.add_mesh(
        cone,
        color="magenta",
        label="Cubed-sphere north pole",
        pickable=False,
        reset_camera=False,
        render=False,
    )

    geo_reference, geo_point, geo_direction = create_pole_reference(
        *GEOSTROPHIC_NORTH_POLE
    )
    longitude = np.deg2rad(GEOSTROPHIC_NORTH_POLE[0])
    east = np.asarray([-np.sin(longitude), np.cos(longitude), 0.0])
    flag_top = geo_point + geo_direction * 0.16 * POLE_MARKER_SCALE
    flag_points = np.vstack(
        (
            geo_point,
            flag_top,
            flag_top + east * 0.09 * POLE_MARKER_SCALE,
            flag_top
            - geo_direction * 0.08 * POLE_MARKER_SCALE
            + east * 0.09 * POLE_MARKER_SCALE,
        )
    )
    flag = pv.PolyData(
        flag_points,
        faces=np.asarray([3, 1, 2, 3]),
        lines=np.asarray([2, 0, 1]),
    )
    copy_geovista_metadata(flag, geo_reference)
    plotter.add_mesh(
        flag,
        color="gold",
        label="Geostrophic north pole",
        line_width=3.0 * POLE_MARKER_SCALE,
        pickable=False,
        reset_camera=False,
        render=False,
    )
    labels = ("Cubed-sphere north pole", "Geostrophic north pole")
    label_padding = "      "
    label_trailing_padding = "  "
    legend_text = "\n".join(
        f"{label_padding}{label}{label_trailing_padding}"
        for label in labels
    )

    class RoundedLegendPanel(vtkPythonItem):
        class ItemWrapper:
            def Initialize(self, _item):
                return True

            def Paint(self, item, painter):
                return item.paint(painter)

        def __init__(self):
            super().__init__()
            self.SetPythonObject(self.ItemWrapper())
            self.bounds = (0.0, 0.0, 0.0, 0.0)
            self.brush = vtkBrush()
            self.brush.SetColor(255, 255, 255, 255)
            self.pen = vtkPen()
            self.pen.SetOpacity(0)

        def set_bounds(self, bounds):
            self.bounds = bounds
            self.Modified()

        def paint(self, painter):
            left, bottom, width, height = self.bounds
            right = left + width
            top = bottom + height
            radius = min(9.0, width / 4.0, height / 2.0)
            corners = (
                (right - radius, bottom + radius, -90.0),
                (right - radius, top - radius, 0.0),
                (left + radius, top - radius, 90.0),
                (left + radius, bottom + radius, 180.0),
            )
            x_points = []
            y_points = []
            for centre_x, centre_y, start_angle in corners:
                for step in range(9):
                    angle = math.radians(start_angle + step * 90.0 / 8.0)
                    x_points.append(centre_x + radius * math.cos(angle))
                    y_points.append(centre_y + radius * math.sin(angle))
            painter.ApplyPen(self.pen)
            painter.ApplyBrush(self.brush)
            painter.DrawPolygon(x_points, y_points, len(x_points))
            return True

    legend_panel = RoundedLegendPanel()
    legend_scene = vtkContextScene()
    legend_scene.AddItem(legend_panel)
    legend_panel_actor = vtkContextActor()
    legend_panel_actor.SetScene(legend_scene)
    plotter.renderer.AddActor(legend_panel_actor)
    legend_scene.SetRenderer(plotter.renderer)

    legend_background = plotter.add_text(
        legend_text,
        position=(0, 0),
        font_size=6,
        color="black",
        render=False,
    )
    text_property = legend_background.GetTextProperty()
    text_property.SetJustificationToLeft()
    text_property.SetVerticalJustificationToBottom()
    text_property.SetLineSpacing(1.5)
    text_property.SetBackgroundOpacity(0.0)
    text_property.SetFrame(False)

    legend = plotter.add_legend(
        labels=[
            (" ", "magenta", "triangle"),
            (" ", "gold", "triangle"),
        ],
        loc="lower right",
        size=(0.05, 0.06),
        bcolor="white",
        border=False,
        background_opacity=0.0,
    )
    legend.SetUseBackground(False)
    legend.SetBorder(False)

    padding_bounds = [0, 0, 0, 0]
    has_padding_bounds = vtkTextRenderer.GetInstance().GetBoundingBox(
        text_property,
        label_padding,
        padding_bounds,
        plotter.render_window.GetDPI(),
    )
    if not has_padding_bounds:
        raise RuntimeError("Unable to measure pole legend text padding")
    label_padding_width = padding_bounds[1] - padding_bounds[0]
    return (
        legend,
        legend_background,
        legend_panel,
        label_padding_width,
        36.0,
    )


def plot_meshes(
    cube_mesh,
    eaves,
    panel_number,
    show_coastlines=True,
    show_texture=True,
    window_title="PyVista - Eave Viewer",
):
    """Plot the cubed sphere with interactive layer and eave visibility."""
    import sys

    import geovista as gv
    import numpy as np
    import pyvista as pv
    from geovista.common import to_cartesian
    from geovista.geodesic import panel
    from geovista.gridlines import (
        create_meridian_labels,
        create_parallel_labels,
    )

    if panel_number not in eaves:
        raise ValueError(
            f"Panel number must be between 1 and 6, got {panel_number}"
        )

    plotter = gv.GeoPlotter()
    render_window = plotter.render_window
    window_width, window_height = plotter.window_size

    def ui_margin_pixels():
        return math.ceil(UI_MARGIN_MM * render_window.GetDPI() / 25.4)

    radio_button_size = 24
    radio_label_gap = 10
    radio_label_offset = radio_button_size + radio_label_gap
    radio_label_font_size = 9
    radio_label_y_offset = 3
    radio_textures = []

    def create_radio_texture(color, selected):
        y_coords, x_coords = np.ogrid[:radio_button_size, :radio_button_size]
        centre = (radio_button_size - 1) / 2
        distance = np.sqrt((x_coords - centre) ** 2 + (y_coords - centre) ** 2)
        outer_radius = radio_button_size / 2 - 1
        pixels = np.zeros((radio_button_size, radio_button_size, 4), dtype=np.uint8)
        circle = distance <= outer_radius
        pixels[circle] = (245, 245, 245, 255)
        border = circle & (distance >= outer_radius - 2)
        pixels[border] = (*color, 255)
        if selected:
            dot = distance <= radio_button_size * 0.22
            pixels[dot] = (*color, 255)

        texture = pv.ImageData(dimensions=(radio_button_size, radio_button_size, 1))
        texture.point_data["texture"] = pixels.reshape((-1, 4))
        return texture

    def style_radio_button(widget, color):
        off_texture = create_radio_texture(color, selected=False)
        on_texture = create_radio_texture(color, selected=True)
        representation = widget.GetRepresentation()
        representation.SetButtonTexture(0, off_texture)
        representation.SetButtonTexture(1, on_texture)
        radio_textures.extend((off_texture, on_texture))

    opaque_baselayer_actor = None
    coastlines_actor = None
    relief_actor = None

    def ensure_opaque_baselayer():
        nonlocal opaque_baselayer_actor
        if opaque_baselayer_actor is None:
            opaque_baselayer_actor = plotter.add_base_layer(
                color="lightsteelblue",
                render=False,
            )
            opaque_baselayer_actor.GetProperty().SetOpacity(1.0)
            opaque_baselayer_actor.SetVisibility(
                relief_actor is None or not relief_actor.GetVisibility()
            )
        return opaque_baselayer_actor

    def toggle_coastlines(visible):
        nonlocal coastlines_actor
        if visible:
            if coastlines_actor is None:
                coastlines_actor = plotter.add_coastlines(
                    resolution="110m",
                    color="white",
                )
            else:
                coastlines_actor.SetVisibility(True)
        elif coastlines_actor is not None:
            coastlines_actor.SetVisibility(False)

    def toggle_relief(visible):
        nonlocal relief_actor
        if visible:
            if relief_actor is None:
                relief_actor = plotter.add_base_layer(
                    texture=gv.natural_earth_1()
                )
            else:
                relief_actor.SetVisibility(True)
            if opaque_baselayer_actor is not None:
                opaque_baselayer_actor.SetVisibility(False)
        else:
            if relief_actor is not None:
                relief_actor.SetVisibility(False)
            ensure_opaque_baselayer().SetVisibility(True)

    toggle_coastlines(show_coastlines)
    toggle_relief(show_texture)
    margin = ui_margin_pixels()
    coastlines_y = window_height - radio_button_size - margin
    coastlines_widget = plotter.add_checkbox_button_widget(
        toggle_coastlines,
        value=show_coastlines,
        position=(margin, coastlines_y),
        size=radio_button_size,
    )
    style_radio_button(coastlines_widget, (60, 110, 170))
    coastlines_label = plotter.add_text(
        "Coastlines",
        position=(
            margin + radio_label_offset,
            coastlines_y + radio_label_y_offset,
        ),
        font_size=radio_label_font_size,
    )
    relief_y = coastlines_y - 35
    relief_widget = plotter.add_checkbox_button_widget(
        toggle_relief,
        value=show_texture,
        position=(margin, relief_y),
        size=radio_button_size,
    )
    style_radio_button(relief_widget, (60, 110, 170))
    relief_label = plotter.add_text(
        "Natural Earth relief",
        position=(
            margin + radio_label_offset,
            relief_y + radio_label_y_offset,
        ),
        font_size=radio_label_font_size,
    )

    complete_mesh = to_polydata(cube_mesh, zlevel=60)
    cube_mesh_actor = plotter.add_mesh(
        complete_mesh,
        style="wireframe",
        color="black",
        edge_color="black",
        line_width=1.0,
        render=False,
    )
    cube_mesh_actor.SetVisibility(False)
    actors_before_graticule = {
        id(actor) for actor in plotter.renderer.actors.values()
    }
    graticule_mesh_args = {
        "color": "#ff8c00",
        "line_width": 2.0,
        "pickable": False,
        "reset_camera": False,
        "render": False,
    }
    plotter.add_meridians(
        step=45.0,
        zlevel=GRATICULE_ZLEVEL,
        show_labels=False,
        mesh_args=graticule_mesh_args.copy(),
    )
    plotter.add_parallels(
        step=30.0,
        zlevel=GRATICULE_ZLEVEL,
        show_labels=False,
        mesh_args=graticule_mesh_args.copy(),
    )
    meridian_longitudes = np.arange(-180.0, 180.0, 45.0)
    parallel_latitudes = np.arange(-60.0, 61.0, 30.0)
    parallel_longitudes = np.arange(-135.0, 180.0, 90.0)
    label_longitudes = np.concatenate(
        (
            meridian_longitudes,
            np.tile(parallel_longitudes, parallel_latitudes.size),
        )
    )
    label_latitudes = np.concatenate(
        (
            np.full(meridian_longitudes.size, -15.0),
            np.repeat(parallel_latitudes, parallel_longitudes.size),
        )
    )
    graticule_labels = create_meridian_labels(meridian_longitudes.tolist())
    parallel_labels = create_parallel_labels(parallel_latitudes.tolist())
    graticule_labels.extend(
        label
        for parallel_label in parallel_labels
        for label in (parallel_label,) * parallel_longitudes.size
    )
    plotter.add_point_labels(
        to_cartesian(
            label_longitudes,
            label_latitudes,
            zlevel=GRATICULE_ZLEVEL,
        ),
        graticule_labels,
        font_size=14,
        text_color="black",
        shape=True,
        shape_color="white",
        shape_opacity=0.75,
        show_points=False,
        always_visible=False,
        pickable=False,
        reset_camera=False,
        render=False,
    )
    graticule_actors = tuple(
        actor
        for actor in plotter.renderer.actors.values()
        if id(actor) not in actors_before_graticule
    )

    def toggle_graticule(visible):
        for actor in graticule_actors:
            actor.SetVisibility(visible)

    graticules_y = relief_y - 35
    graticules_widget = plotter.add_checkbox_button_widget(
        toggle_graticule,
        value=True,
        position=(margin, graticules_y),
        size=radio_button_size,
    )
    style_radio_button(graticules_widget, (60, 110, 170))
    graticules_label = plotter.add_text(
        "Graticules",
        position=(
            margin + radio_label_offset,
            graticules_y + radio_label_y_offset,
        ),
        font_size=radio_label_font_size,
    )
    (
        legend,
        pole_legend_background,
        pole_legend_panel,
        pole_legend_label_padding_width,
        pole_legend_marker_column_width,
    ) = add_north_pole_markers(plotter, cube_mesh)

    panel_region_actors = []
    for region_name in PANEL_REGIONS:
        region = panel(region_name)
        actor = plotter.add_mesh(
            region.boundary(complete_mesh),
            color="red",
            line_width=3.0,
            render=False,
        )
        actor.SetVisibility(False)
        panel_region_actors.append(actor)

    def toggle_cube_mesh(visible):
        cube_mesh_actor.SetVisibility(visible)
        for actor in panel_region_actors:
            actor.SetVisibility(visible)

    cube_mesh_y = graticules_y - 35
    cube_mesh_widget = plotter.add_checkbox_button_widget(
        toggle_cube_mesh,
        value=False,
        position=(margin, cube_mesh_y),
        size=radio_button_size,
    )
    style_radio_button(cube_mesh_widget, (60, 110, 170))
    cube_mesh_label = plotter.add_text(
        "Cubed-Sphere mesh",
        position=(
            margin + radio_label_offset,
            cube_mesh_y + radio_label_y_offset,
        ),
        font_size=radio_label_font_size,
    )

    eave_actors = {}
    eave_labels = {}
    eave_centres = {}
    eave_widgets = {}
    selected_panel = [panel_number]
    preload_label_font_size = 12
    preload_label = plotter.add_text(
        "Waiting to prepare eave meshes...",
        position=(window_width - margin, margin),
        font_size=preload_label_font_size,
    )
    preload_label.GetTextProperty().SetJustificationToRight()
    prepared_eaves = {}
    preload_index = 0
    preload_errors = {}
    eave_numbers = sorted(eaves)
    preload_timer_id = None
    preload_observer_id = None
    resize_observer_id = None

    def set_eave_edge_style(eave_number, actor):
        mesh_property = actor.GetProperty()
        if eave_number == selected_panel[0]:
            mesh_property.SetEdgeColor(1.0, 1.0, 1.0)
            mesh_property.SetLineWidth(3.0)
        else:
            colour = EAVE_COLORS[eave_number]
            rgb = tuple(
                int(colour[index:index + 2], 16) / 255.0
                for index in (1, 3, 5)
            )
            mesh_property.SetEdgeColor(*rgb)
            mesh_property.SetLineWidth(1.0)

    def select_eave(eave_number):
        selected_panel[0] = eave_number
        for number, actor in eave_actors.items():
            set_eave_edge_style(number, actor)
        plotter.render()

    def toggle_eave_highlight(eave_number):
        if selected_panel[0] == eave_number:
            select_eave(None)
        else:
            select_eave(eave_number)

    def create_eave_actor(eave_number):
        eave_polydata, centre = prepared_eaves[eave_number]
        actor = plotter.add_mesh(
            eave_polydata,
            style="surface",
            color=EAVE_COLORS[eave_number],
            show_edges=True,
            edge_color=EAVE_COLORS[eave_number],
            edge_opacity=1.0,
            line_width=1.0,
            reset_camera=False,
            render=False,
        )
        # GeoVista probes GPU opacity support each time opacity is passed here.
        actor.GetProperty().SetOpacity(EAVE_OPACITY)
        actor.SetVisibility(False)
        eave_actors[eave_number] = actor
        set_eave_edge_style(eave_number, actor)

        eave_centres[eave_number] = centre

    def toggle_eave_visibility(eave_number, visible):
        if eave_number not in prepared_eaves:
            return

        if visible:
            eave_actors[eave_number].SetVisibility(True)
            if eave_number not in eave_labels:
                eave_labels[eave_number] = plotter.add_point_labels(
                    [eave_centres[eave_number]],
                    [str(eave_number)],
                    font_size=20,
                    text_color="white",
                    shape="rounded_rect",
                    shape_color=EAVE_COLORS[eave_number],
                    shape_opacity=0.9,
                    show_points=False,
                    pickable=False,
                    reset_camera=False,
                    render=False,
                )
            eave_labels[eave_number].SetVisibility(True)
        else:
            eave_actors[eave_number].SetVisibility(False)
            if eave_number in eave_labels:
                eave_labels[eave_number].SetVisibility(False)
            if selected_panel[0] == eave_number:
                next_panel = next(
                    (
                        number for number, actor in eave_actors.items()
                        if actor.GetVisibility()
                    ),
                    None,
                )
                select_eave(next_panel)

    def prepare_eave_mesh(eave_number):
        polydata = to_polydata(eaves[eave_number], zlevel=61 + eave_number)
        return polydata, surface_centre(polydata)

    def update_preload_message():
        if preload_index >= len(eave_numbers) and not preload_errors:
            preload_label.SetVisibility(False)
            return

        if preload_index < len(eave_numbers):
            message = (
                f"Processing eave mesh {eave_numbers[preload_index]} "
                f"({preload_index + 1} of {len(eave_numbers)})..."
            )
        else:
            message = "Eave mesh processing complete."
        if preload_errors:
            failed_panels = ", ".join(str(number) for number in preload_errors)
            message += f" Failed panel(s): {failed_panels}."
        preload_label.SetVisibility(True)
        preload_label.SetInput(message)

    def process_next_preload():
        nonlocal preload_index
        update_preload_message()
        if preload_index >= len(eave_numbers):
            stop_preload_timer()
            ensure_opaque_baselayer()
            plotter.render()
            return

        eave_number = eave_numbers[preload_index]
        plotter.render()
        try:
            prepared_eaves[eave_number] = prepare_eave_mesh(eave_number)
        except Exception as error:
            preload_errors[eave_number] = error
            print(
                f"Failed to prepare eave mesh {eave_number}: {error}",
                file=sys.stderr,
            )
        else:
            create_eave_actor(eave_number)
            widget, label = eave_widgets[eave_number]
            widget.SetEnabled(True)
            widget.GetRepresentation().SetVisibility(True)
            label.SetVisibility(True)

        preload_index += 1

    def stop_preload_timer():
        nonlocal preload_timer_id, preload_observer_id
        interactor = plotter.iren
        if preload_timer_id is not None:
            if interactor is not None:
                interactor.destroy_timer(preload_timer_id)
            preload_timer_id = None
        if preload_observer_id is not None:
            if interactor is not None:
                interactor.remove_observer(preload_observer_id)
            preload_observer_id = None

    def remove_resize_observer():
        nonlocal resize_observer_id
        if resize_observer_id is not None:
            render_window.RemoveObserver(resize_observer_id)
            resize_observer_id = None

    def cleanup_preloader(_caller=None, _event=None):
        stop_preload_timer()
        remove_resize_observer()

    def poll_preload(_caller, _event):
        process_next_preload()

    def select_label_at_click(click_position):
        """Select an eave when its projected centre label is clicked."""
        renderer = plotter.renderer
        click_x, click_y = click_position
        closest_panel = None
        closest_distance = 24.0 ** 2
        for number, centre in eave_centres.items():
            label = eave_labels.get(number)
            if label is None or not label.GetVisibility():
                continue
            renderer.SetWorldPoint(*centre, 1.0)
            renderer.WorldToDisplay()
            label_x, label_y, _ = renderer.GetDisplayPoint()
            distance = (click_x - label_x) ** 2 + (click_y - label_y) ** 2
            if distance <= closest_distance:
                closest_panel = number
                closest_distance = distance
        if closest_panel is not None:
            toggle_eave_highlight(closest_panel)

    plotter.track_click_position(
        select_label_at_click,
        side="left",
        viewport=True,
    )

    eave_checkbox_x = window_width - margin - 150

    for eave_number in sorted(eaves):
        position_y = (
            window_height
            - radio_button_size
            - margin
            - (eave_number - 1) * 35
        )
        widget = plotter.add_checkbox_button_widget(
            lambda visible, number=eave_number: toggle_eave_visibility(
                number,
                visible,
            ),
            value=False,
            position=(eave_checkbox_x, position_y),
            size=radio_button_size,
        )
        colour = EAVE_COLORS[eave_number]
        radio_colour = tuple(
            int(colour[index:index + 2], 16)
            for index in (1, 3, 5)
        )
        style_radio_button(widget, radio_colour)
        label = plotter.add_text(
            f"Eave mesh {eave_number}",
            position=(
                eave_checkbox_x + radio_label_offset,
                position_y + radio_label_y_offset,
            ),
            color=EAVE_COLORS[eave_number],
            font_size=radio_label_font_size,
        )
        widget.SetEnabled(False)
        widget.GetRepresentation().SetVisibility(False)
        label.SetVisibility(False)
        eave_widgets[eave_number] = (widget, label)

    def reposition_controls(_caller=None, _event=None):
        width, height = render_window.GetSize()
        margin = ui_margin_pixels()
        coastlines_y = height - radio_button_size - margin
        relief_y = coastlines_y - 35
        graticules_y = relief_y - 35
        cube_mesh_y = graticules_y - 35
        coastlines_widget.GetRepresentation().PlaceWidget(
            [
                margin,
                margin + radio_button_size,
                coastlines_y,
                coastlines_y + radio_button_size,
                0,
                0,
            ]
        )
        coastlines_label.SetPosition(
            margin + radio_label_offset,
            coastlines_y + radio_label_y_offset,
        )
        relief_widget.GetRepresentation().PlaceWidget(
            [
                margin,
                margin + radio_button_size,
                relief_y,
                relief_y + radio_button_size,
                0,
                0,
            ]
        )
        relief_label.SetPosition(
            margin + radio_label_offset,
            relief_y + radio_label_y_offset,
        )
        graticules_widget.GetRepresentation().PlaceWidget(
            [
                margin,
                margin + radio_button_size,
                graticules_y,
                graticules_y + radio_button_size,
                0,
                0,
            ]
        )
        graticules_label.SetPosition(
            margin + radio_label_offset,
            graticules_y + radio_label_y_offset,
        )
        cube_mesh_widget.GetRepresentation().PlaceWidget(
            [
                margin,
                margin + radio_button_size,
                cube_mesh_y,
                cube_mesh_y + radio_button_size,
                0,
                0,
            ]
        )
        cube_mesh_label.SetPosition(
            margin + radio_label_offset,
            cube_mesh_y + radio_label_y_offset,
        )
        preload_label.SetPosition(width - margin, margin)

        eave_x = width - margin - 150
        for number, (widget, label) in eave_widgets.items():
            eave_y = (
                height
                - radio_button_size
                - margin
                - (number - 1) * 35
            )
            widget.GetRepresentation().PlaceWidget(
                [
                    eave_x,
                    eave_x + radio_button_size,
                    eave_y,
                    eave_y + radio_button_size,
                    0,
                    0,
                ]
            )
            label.SetPosition(
                eave_x + radio_label_offset,
                eave_y + radio_label_y_offset,
            )

        legend_size = [0.0, 0.0]
        pole_legend_background.GetSize(plotter.renderer, legend_size)
        text_width, text_height = legend_size
        panel_padding_x = 12
        panel_padding_y = 7
        panel_width = text_width + panel_padding_x * 2
        panel_height = text_height + panel_padding_y * 2
        legend_bottom = margin + preload_label_font_size * 2 + 8
        legend_left = width - margin - panel_width
        text_x = legend_left + panel_padding_x
        text_y = legend_bottom + panel_padding_y
        pole_legend_panel.set_bounds(
            (legend_left, legend_bottom, panel_width, panel_height)
        )
        pole_legend_background.SetPosition(text_x, text_y)
        marker_actor_x = (
            text_x
            + pole_legend_label_padding_width
            - 12
            - pole_legend_marker_column_width * 0.6
        )
        marker_height = text_height * 1.55
        marker_y = text_y + text_height * 0.28 - marker_height * 0.31
        legend.SetPosition(
            marker_actor_x / width,
            marker_y / height,
        )
        legend.SetPosition2(
            pole_legend_marker_column_width / width,
            marker_height / height,
        )
        axes_widget.SetViewport(
            (
                margin / width,
                margin / height,
                0.2 + margin / width,
                0.2 + margin / height,
            )
        )

    plotter.add_axes()
    axes_widget = plotter.renderer.axes_widget
    reposition_controls()
    resize_observer_id = render_window.AddObserver(
        "WindowResizeEvent",
        reposition_controls,
    )

    preload_timer_id = plotter.iren.create_timer(100)
    preload_observer_id = plotter.iren.add_observer("TimerEvent", poll_preload)
    try:
        plotter.show(
            title=window_title,
            before_close_callback=cleanup_preloader,
        )
    finally:
        cleanup_preloader()


def main(argv=None):
    """Run the mesh visualiser."""
    parser = create_parser()
    args = parser.parse_args(argv)
    if not args.mesh_file.is_file():
        parser.error(f"Mesh file does not exist: {args.mesh_file}")

    try:
        mesh_name, meshes = load_mesh_collection(args.mesh_file, args.mesh_name)
        print(f"Mesh collection: {mesh_name}")
        cube_mesh, eaves = separate_cube_and_eaves(meshes)
        print(
            f"Collection contains one cubed-sphere mesh and "
            f"{len(eaves)} eave meshes for its six panels"
        )
        plot_meshes(
            cube_mesh,
            eaves,
            args.panel,
            show_coastlines=args.coastlines,
            show_texture=args.natural_earth,
            window_title=f"PyVista - Eave Viewer ({args.mesh_file.name})",
        )
    except ValueError as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
