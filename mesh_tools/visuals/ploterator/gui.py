##############################################################################
# (c) Crown copyright 2024 Met Office. All rights reserved.
# The file LICENCE, distributed with this code, contains details of the terms
# under which the code may be used.
##############################################################################
# Some of the content of this file has been produced with the assistance of
# Met Office GitHub Copilot Business.
# - Met Office GitHub Copilot Business (GPT-6 Luna); PR: EaveMeshes (branch)
# - Met Office GitHub Copilot Business (GPT-6 Luna); PR: LFRicAgent (branch)
##############################################################################
"""
Graphical user interface for Ploterator
"""

import threading
import time
import tkinter as tk
from tkinter import filedialog, ttk
import warnings
from pathlib import Path

import geovista as gv  # type: ignore
from geovista.common import to_cartesian  # type: ignore
from geovista.gridlines import (  # type: ignore
    create_meridian_labels, create_parallel_labels)
import iris  # type: ignore
import numpy as np
import pyvista as pv  # type: ignore
from vtkmodules.vtkRenderingCore import (  # type: ignore
    vtkActor2D, vtkPolyDataMapper2D)

# Dask builds a placeholder masked array for the UGRID connectivities using
# numpy's default float fill value (1e20), which cannot be cast to an integer.
# Iris still applies the _FillValue stored in the file, so only this warning
# is hidden.
warnings.filterwarnings(
    "ignore",
    message="invalid value encountered in cast",
    category=RuntimeWarning,
    module=r"numpy\.ma\.core",
)


class GPUInfoCache:
    """
    Query the GPU once, in the background. GeoVista asks pyvista for the GPU
    details on every mesh it adds, and each query starts a Python subprocess
    that opens an OpenGL context, which takes seconds.
    """

    def __init__(self):
        self.info = None
        self.thread = None
        self.lock = threading.Lock()
        self.original = pv.GPUInfo

    def start(self):
        """Begin the query without waiting for it."""
        with self.lock:
            if self.thread is None:
                self.thread = threading.Thread(target=self.query,
                                               daemon=True)
                self.thread.start()

    def query(self):
        self.info = self.original()

    def __call__(self):
        self.start()
        self.thread.join()
        return self.info


pv.GPUInfo = GPUInfoCache()


class Dimensions:
    """
    A class to hold all the window dimension information
    """

    # Main window dimensions
    window_width = 480
    window_height = 320
    window_geometry = str(window_width) + 'x' + str(window_height)

    # Locations (pixels)
    x_caption = 10
    x_input = 85
    x_button = int(0.02 * window_width)

    # Vertical locations of objects
    y_file_box = 10
    y_field_box = 40
    y_z_box = 70
    y_time_box = 100
    y_extract_field_button = 140

    # Dimensions (pixels)
    caption_width = 70
    input_width = 220
    button_width = 100
    row_height = 24


class CubeInfo:
    """
    A class to hold the extracted cube information
    """

    def __init__(self):
        self.reset()

    def reset(self):
        """Forget everything about the previously extracted field."""
        self.var_name = None
        self.name = None
        self.time_list = []
        self.z_list = []
        self.cube = None
        self.time_name = " "
        self.z_name = " "
        self.regular_time = True
        self.lat_name = " "
        self.lon_name = " "
        self.selected_time = None
        self.selected_z = None

    def insert_time(self, point):
        self.time_list.append(point)

    def insert_z(self, point):
        self.z_list.append(point)

    def insert_cube(self, cube):
        self.cube = cube
        self.name = cube.name()
        self.var_name = cube.var_name

    def blank_time(self):
        self.time_name = " "

    def blank_z(self):
        self.z_name = " "


class Settings:
    """
    A class to hold settings
    """

    cmap_list = ["ice", "seismic", "hsv", "twilight_shifted", "terrain", "jet",
                 "RdBu"]

    def __init__(self):
        self.vmax = None
        self.vmin = None
        self.cmap_index = 0
        self.lighting = True


# Make global variables
cubeinfo = CubeInfo()
settings = Settings()

# Size, in pixels, of the points used to draw edge-located data
POINT_SIZE = 4

# Layout of the layer toggles in the control panel
TOGGLE_X = 315
TOGGLE_Y = 56
TOGGLE_PITCH = 24
GRATICULE_ZLEVEL = 20
GRATICULE_MERIDIAN_STEP = 45.0
GRATICULE_PARALLEL_STEP = 30.0
PLOT_WIDTH = 800
PLOT_HEIGHT = 600

# Font sizes at the default plot size. They are scaled with the plot window.
TITLE_FONT_OFFSET = 0  # points above the label font
TITLE_LINE_SPACING = 1.2
PANEL_HEIGHT = 195
HEADER_HEIGHT = 20
TITLE_MARGIN = 6  # pixels from the top right corner
TOGGLE_FONT_SIZE = 9
GRATICULE_FONT_SIZE = 12
SCALAR_BAR_TITLE_GAP = 3  # pixels between the bar labels and its title
LABEL_HEIGHT_FACTOR = 1.4  # label height in pixels per font point
# Translucent rounded boxes behind the plot annotations
PANEL_NAMES = ('title', 'colour_bar', 'axes')
TIME_PLAY_INTERVAL_MS = 500  # pause between frames when playing
LABEL_OVERHANG_FACTOR = 2.0
BAR_BOX_LEFT = 0.3  # colour bar box start, as a fraction of the width
PANEL_OPACITY = 0.55
PANEL_PADDING = 6  # pixels
PANEL_RADIUS = 8  # pixels
AXES_RADIUS = 0.4  # of the smaller side of the axes viewport
MIN_FONT_SCALE = 0.5
MAX_FONT_SCALE = 1.5
MIN_FONT_SIZE = 10
PUMP_INTERVAL_MS = 10
MAX_SPIN_STEP_SECONDS = 0.25
# Earth axes in the plot's Cartesian frame: polar, then the equatorial axes
# through 0 and 90 degrees east.
SPIN_AXES = {
    'Off': None,
    'Polar axis': (0.0, 0.0, 1.0),
    'Equatorial 0\u00b0E': (1.0, 0.0, 0.0),
    'Equatorial 90\u00b0E': (0.0, 1.0, 0.0),
}

# Meshes with more cells than this are thinned while dragging
LOW_DETAIL_CELLS = 200000

# Each mouse wheel step starts and ends an interaction, so full detail only
# returns once the wheel has been still for this long.
WHEEL_SETTLE_SECONDS = 0.25
CONTROL_PANEL_WIDTH = 300


def fix_cube(cube):
    ###########
    # Sometimes LFRic cubes are missing a z coordinate. If this is so then
    # add it here.
    ###########
    
    missing_dim = -1

    ndims = len(cube.shape)
    found_dim_array = np.full(ndims, False, dtype=bool)

    for coord in cube.coords():
        for coord_index in coord.cube_dims(cube):
            found_dim_array[coord_index] = True

    for dim in range(ndims):
        if not found_dim_array[dim]:
            missing_dim = dim
            dim_size = cube.shape[dim]

    if missing_dim > -1:
        dim_points = np.arange(1, dim_size + 1)
        dim_coord = iris.coords.DimCoord(dim_points,
                                         long_name='unknown_z_coordinate')
        cube.add_dim_coord(dim_coord, missing_dim)

    ##########
    # Some cubes have scalar coordinates that interfere with further
    # processing. Remove these now.
    ##########

    for coord in cube.coords():
        if len(coord.cube_dims(cube)) == 0:
            cube.remove_coord(coord)

    ##########
    # Some cubes have duplicate coordinates that interfere with further
    # processing. Remove these now.
    ##########

    coord_used = np.zeros_like(cube.shape, dtype=int)
    for coord in cube.coords():
        dims = coord.cube_dims(cube)
        if len(dims) > 0:
            dim = dims[0]
            coord_used[dim] = coord_used[dim] + 1
            if 'latitude' not in coord.name() and 'longitude' not in coord.name():
                if coord_used[dim] > 1:
                    cube.remove_coord(coord)

    ##########
    # Remove auxiliary coordinates like 'full_levels' and 'half_levels' that
    # are present in LFRic data but not needed for 2D plotting.
    # These are coordinate bounds or alternative level representations that
    # can interfere with mesh construction if they have more points than
    # the actual data dimension.
    # HOWEVER: Don't remove them if they're the only coordinate covering
    # a dimension. Instead, rename them to unknown_z_coordinate.
    # TODO: Properly categorise auxiliary vs dimension coordinates and handle
    # them appropriately for all data formats.
    ##########
    coords_to_remove = []
    coords_to_rename = []
    
    for coord in cube.coords():
        coord_name = coord.name().lower()
        # LFRic-specific: identify level-related auxiliary coordinates
        aux_names = ['full_level', 'half_level', 'full_height', 'half_height']
        if any(x in coord_name for x in aux_names):
            # Check if this coordinate covers any dimensions
            dims = coord.cube_dims(cube)
            if len(dims) > 0:
                # Check if this is the ONLY coordinate covering this dimension
                dim = dims[0]
                is_only_coord = True
                for other_coord in cube.coords():
                    if other_coord is not coord:
                        if dim in other_coord.cube_dims(cube):
                            is_only_coord = False
                            break
                
                if is_only_coord:
                    # This coordinate is essential - rename it instead of removing
                    coords_to_rename.append((coord, 'unknown_z_coordinate'))
                else:
                    # Safe to remove
                    coords_to_remove.append(coord)
            else:
                # No dimensions, safe to remove
                coords_to_remove.append(coord)

    for coord in coords_to_remove:
        try:
            cube.remove_coord(coord)
        except Exception:
            pass  # Coordinate might already be removed
    
    for coord, new_name in coords_to_rename:
        try:
            # Create new coordinate with new name but same data
            dims = coord.cube_dims(cube)
            if isinstance(coord, iris.coords.DimCoord):
                new_coord = iris.coords.DimCoord(coord.points,
                                                long_name=new_name,
                                                units=coord.units)
            else:
                new_coord = iris.coords.AuxCoord(coord.points,
                                                long_name=new_name,
                                                units=coord.units)
            cube.remove_coord(coord)
            cube.add_dim_coord(new_coord, dims[0])
        except Exception as e:
            print(f"DEBUG fix_cube: Failed to rename coordinate: {e}")


# Put a message into a pop-up box
def message_box(message):
    message_window = tk.Toplevel()
    message_window.title('message_box')
    message_window.option_add("*font", "lucida 12")
    text_box = tk.Text(message_window, height=4, width=50, bg='mistyrose')
    text_box.pack()
    text_box.insert(tk.END, message)
    message_window.grab_set()
    message_window.wait_window()


# Define a function to extract the field from the cubelist
def extract_field(mylist, field_name_box, cubelist, z_list_box, time_list_box,
                  z_name_box, time_name_box):

    # Clear stuff
    field_name_box.delete(0, tk.END)
    cubeinfo.reset()
    z_size = 0
    time_size = 0

    # Get the var_name from the list
    index = mylist.curselection()
    if len(index) > 0:
        var_name_tuple = mylist.get(index[0])
        if type(var_name_tuple) is str:
            var_name = var_name_tuple
        else:
            var_name = var_name_tuple[0]

        # Extract just the cube you want
        name_constraint = iris.NameConstraint(var_name=var_name)
        matches = cubelist.extract(name_constraint)
        if len(matches) == 0:
            message_box('Unable to find a field called ' + var_name)
            return
        cube = matches[0]

        # Fix the cube if needed
        fix_cube(cube)

        # Fill in the field name box
        field_name = cube.name()
        field_name_box.insert(0, field_name)

        # Clear the list boxes
        z_list_box.delete(0, tk.END)
        time_list_box.delete(0, tk.END)

        # Get the z and time coordinates
        for coords in cube.coords():
            if 'latitude' in coords.name():
                cubeinfo.lat_name = coords.name()
            elif 'longitude' in coords.name():
                cubeinfo.lon_name = coords.name()
            elif 'time' in coords.name():
                cubeinfo.time_name = coords.name()

                # Is this a regular time coordinate
                if coords.units.name != 'unknown':
                    cubeinfo.regular_time = True
                else:
                    cubeinfo.regular_time = False

                for point in coords.points:
                    if cubeinfo.regular_time:
                        date = coords.units.num2date(point)
                        date_str = date.strftime()
                    else:
                        date_str = str(point)
                    time_list_box.insert(tk.END, date_str)
                    cubeinfo.insert_time(point)
                time_size = len(coords.points)
            else:
                cubeinfo.z_name = coords.name()
                for point in coords.points:
                    z_list_box.insert(tk.END, str(point))
                    cubeinfo.insert_z(point)
                z_size = len(coords.points)

        time_name_box.delete(0, tk.END)
        time_name_box.insert(0,
                             "{0} ({1})".format(cubeinfo.time_name, time_size))
        z_name_box.delete(0, tk.END)
        z_name_box.insert(0, "{0} ({1})".format(cubeinfo.z_name, z_size))

        time_list_box.select_set(0)
        z_list_box.select_set(0)

        cubeinfo.insert_cube(cube)


# Check that the only remaining coordinates are latitudes and longitudes
# If return_code == 1 then there are some known coordinates that you have to
# click on
# If return_code == 2 then there are some unknown coordinates (no further
# fixes can be done)
def check_remaining_coords(cube):
    return_code = 0
    missing_coords_str = ''

    for coords in cube.coords():
        if 'latitude' in coords.name():
            pass
        elif 'longitude' in coords.name():
            pass
        elif cubeinfo.z_name == coords.name():
            if len(coords.points) > 1:
                return_code = 1
                missing_coords_str = missing_coords_str + ' ' + cubeinfo.z_name
        elif cubeinfo.time_name == coords.name():
            if len(coords.points) > 1:
                return_code = 1
                missing_coords_str \
                    = missing_coords_str + ' ' + cubeinfo.time_name
        else:
            if len(coords.points) > 1:
                return_code = 2
                missing_coords_str \
                    = missing_coords_str + ' ' + coords.name()

    if return_code == 1:
        message_box(
            'You need to select coordinates that you want\nto plot.\n'
            'Missing coordinates = ' +
            missing_coords_str)
    if return_code == 2:
        message_box(
            'Unfortunately it appears that you have more coordinates than '
            'can be supported by Ploterator.\nMissing coordinates = ' +
            missing_coords_str)

    return return_code


# Run some constraints to reduce the cube down to just lats and lons. The
# selected time and level are recorded in cubeinfo for use in the title.
def run_constraints(toplot_cube, z_list_box, time_list_box):
    cubeinfo.selected_time = None
    cubeinfo.selected_z = None

    # Constrain by time
    if cubeinfo.time_name != " ":
        index = time_list_box.curselection()
        if len(index) > 0:
            time_point = cubeinfo.time_list[index[0]]
            cubeinfo.selected_time = time_point
            if cubeinfo.regular_time:
                time_units = toplot_cube.coord(cubeinfo.time_name).units
                time_point = time_units.num2date(time_point)
                cubeinfo.selected_time = time_point
            time_constraint = iris.Constraint(
                coord_values={cubeinfo.time_name: time_point})
            toplot_cube = toplot_cube.extract(time_constraint)

    # Constrain by the z dimension
    if toplot_cube is not None and cubeinfo.z_name != " ":
        index = z_list_box.curselection()
        if len(index) > 0:
            z_point = cubeinfo.z_list[index[0]]
            cubeinfo.selected_z = z_point
            z_constraint = iris.Constraint(
                coord_values={cubeinfo.z_name: z_point})
            toplot_cube = toplot_cube.extract(z_constraint)

    return toplot_cube


def rounded_rectangle(x_min, y_min, x_max, y_max, radius, segments=12):
    """Return a filled rounded rectangle polygon in display coordinates."""
    radius = min(radius, (x_max - x_min) / 2, (y_max - y_min) / 2)
    angles = np.linspace(0.0, np.pi / 2, segments)
    corners = ((x_max - radius, y_max - radius, 0.0),
               (x_min + radius, y_max - radius, 0.5),
               (x_min + radius, y_min + radius, 1.0),
               (x_max - radius, y_min + radius, 1.5))
    points = [(x + radius * np.cos(angle + turn * np.pi),
               y + radius * np.sin(angle + turn * np.pi), 0.0)
              for x, y, turn in corners for angle in angles]
    count = len(points)
    return pv.PolyData(np.array(points),
                       faces=np.hstack(([count], np.arange(count))))


def bar_units(cube):
    """Return the units of the cube to title the colour bar."""
    units = str(cube.units)
    if units in ('unknown', 'no_unit', '1', '1.0'):
        return ''
    return units


GRID_CACHE = {}
RELIEF_CACHE = {}


def relief_texture():
    """
    Return a texture of the Earth's relief. The image is read once and shared,
    since each plot needs its own texture object but not its own copy of the
    pixels.
    """
    if not RELIEF_CACHE:
        texture = gv.natural_earth_1()
        RELIEF_CACHE.update(image=texture.to_image(),
                            interpolate=texture.interpolate,
                            mipmap=texture.mipmap, repeat=texture.repeat)
    texture = pv.Texture(RELIEF_CACHE['image'])
    texture.interpolate = RELIEF_CACHE['interpolate']
    texture.mipmap = RELIEF_CACHE['mipmap']
    texture.repeat = RELIEF_CACHE['repeat']
    return texture


def build_meshes(cube, lat_name, lon_name):
    """
    Build the pyvista meshes for a cube reduced to its horizontal dimension(s).

    Returns the grid cells to outline, the mesh carrying the data, and whether
    the data is drawn as points.
    """
    if cube.mesh is not None:

        # This is field with unstructured latitudes and longitudes (such as
        # LFRic cubesphere UGRID data)
        face_node = cube.mesh.face_node_connectivity
        indices = face_node.indices
        node_lons, node_lats = cube.mesh.node_coords

        # The grid outline depends only on the mesh, so plots share it.
        cached = GRID_CACHE.get(id(cube.mesh))
        if cached is None or cached[0] is not cube.mesh:
            grid = gv.Transform.from_unstructured(
                node_lons.points,
                node_lats.points,
                indices,
                start_index=face_node.start_index,
                zlevel=5,
            )
            cached = GRID_CACHE[id(cube.mesh)] = (cube.mesh, grid)
        mesh_to_plot = cached[1].copy(deep=False)

        if cube.location == 'edge':
            # The mesh has no edge cells, so draw the values at the edge
            # coordinates instead.
            mesh = gv.Transform.from_points(
                cube.coord(lon_name).points,
                cube.coord(lat_name).points,
                data=cube.data,
                name=cube.name(),
            )
            return mesh_to_plot, mesh, True

        # Face data is drawn on the cells, node data on the cell corners.
        mesh = gv.Transform.from_unstructured(
            node_lons.points,
            node_lats.points,
            indices,
            data=cube.data,
            start_index=face_node.start_index,
            name=cube.name(),
        )
        return mesh_to_plot, mesh, False

    # This is structured data
    lats = cube.coord(lat_name).points
    lons = cube.coord(lon_name).points

    if len(lats.shape) == 2:

        # This is a field with 2D longitudes and latitudes (such as NEMO
        # or SI3 output)
        mesh = gv.Transform.from_2d(lons, lats,
                                    data=cube.data,
                                    name=cube.name())

    else:

        # This is a field with 1D longitudes and latitudes (such as NAME
        # output)
        mesh = gv.Transform.from_1d(lons, lats,
                                    data=cube.data,
                                    name=cube.name())

    # remove cells from the mesh with nan values
    mesh = mesh.threshold()

    return mesh.copy(), mesh, False


def view_extent(lats, lons):
    """
    Return the centre latitude and longitude, and the angular extent (all in
    degrees) of the points. Longitudes are treated as circular so that regions
    crossing the dateline are centred correctly.
    """
    lat_centre = float(lats.mean())
    radians = np.deg2rad(lons.ravel())
    lon_centre = float(np.rad2deg(np.arctan2(np.sin(radians).mean(),
                                             np.cos(radians).mean())))
    lon_offsets = (lons.ravel() - lon_centre + 180.0) % 360.0 - 180.0
    lon_range = float(lon_offsets.max() - lon_offsets.min())
    lat_range = float(lats.max() - lats.min())
    extent = max(lat_range, lon_range * np.cos(np.deg2rad(lat_centre)))
    return lat_centre, lon_centre, extent


class ControlPanel:
    """
    Control widgets for a single plot (file, field, level, time selections,
    and buttons). Shared cubelist and settings, but independent selections.
    """

    def __init__(self, master, cubelist, var_name_list, plot_id, file_path):
        self.frame = tk.Frame(master, bg='#bbbdbf', height=PANEL_HEIGHT,
                              width=450, relief=tk.RIDGE, bd=2)
        self.frame.pack_propagate(False)
        self.cubelist = cubelist
        self.var_name_list = var_name_list
        self.plot_id = plot_id
        self.file_path = Path(file_path)
        self.cubeinfo = CubeInfo()
        self.dims = Dimensions()
        self.plot_view = None
        self.on_close = None
        self.collapsed = False
        self.play_job = None
        self.range_key = None
        self.time_range = None

        # Build the control widgets
        self._build_widgets()

    def _build_widgets(self):
        """Create and position all control widgets."""
        dims = self.dims

        # Add a header showing which plot this controls
        self.header = tk.Label(self.frame, bg='#8b8b8b', fg='white',
                               font=('lucida', 9, 'bold'), cursor='hand2')
        self.header.place(x=0, y=0, width=430, height=HEADER_HEIGHT)
        self.header.bind('<Button-1>', self._toggle_collapsed)
        self._update_header()

        # Add a close button (X) on the right side of the header
        close_button = tk.Button(self.frame, text='X', fg='white',
                                 bg='#8b0000', relief=tk.FLAT,
                                 command=self._close,
                                 font=('lucida', 9, 'bold'))
        close_button.place(x=430, y=0, width=20, height=20)

        # Adjust y-offsets to account for header
        y_offset = 20

        # File selection
        file_label = Caption(self.frame, 'File')
        file_label.place(x=dims.x_caption, y=dims.y_file_box + y_offset,
                         width=dims.caption_width, height=dims.row_height)

        self.file_name_box = tk.Label(
            self.frame, text=self.file_path.name, anchor=tk.W,
            bg='white', relief=tk.SUNKEN, bd=1)
        self.file_name_box.place(x=dims.x_input, y=dims.y_file_box + y_offset,
                                 width=dims.input_width,
                                 height=dims.row_height)

        file_button = tk.Button(self.frame, text='...',
                                command=self._open_file_dialog)
        file_button.place(x=dims.x_input + dims.input_width + 5,
                          y=dims.y_file_box + y_offset, width=30,
                          height=dims.row_height)

        # Field selection
        field_label = Caption(self.frame, 'Field')
        field_label.place(x=dims.x_caption, y=dims.y_field_box + y_offset,
                          width=dims.caption_width, height=dims.row_height)

        self.var_list_box = make_dropdown(self.frame, dims.x_input,
                                          dims.y_field_box + y_offset, 20)
        for var_name in self.var_name_list:
            self.var_list_box.insert(tk.END, var_name)

        # Level selection
        z_label = Caption(self.frame, 'Level')
        z_label.place(x=dims.x_caption, y=dims.y_z_box + y_offset,
                      width=dims.caption_width, height=dims.row_height)

        self.z_list_box = make_dropdown(self.frame, dims.x_input,
                                        dims.y_z_box + y_offset, 20)

        # Time selection
        time_label = Caption(self.frame, 'Time')
        time_label.place(x=dims.x_caption, y=dims.y_time_box + y_offset,
                         width=dims.caption_width, height=dims.row_height)

        self.time_list_box = make_dropdown(self.frame, dims.x_input,
                                           dims.y_time_box + y_offset, 20)

        # Layer toggles, to the right of the selections
        self.toggle_vars = {}
        for row, (key, label, value) in enumerate(PlotView.TOGGLES):
            variable = tk.BooleanVar(value=value)
            self.toggle_vars[key] = variable
            toggle = tk.Checkbutton(
                self.frame, text=label, variable=variable, anchor=tk.W,
                bg='#bbbdbf', activebackground='#bbbdbf', bd=0,
                highlightthickness=0, font=('lucida', 9),
                command=lambda key=key, variable=variable:
                    self._set_layer(key, variable.get()))
            toggle.place(x=TOGGLE_X, y=TOGGLE_Y + row * TOGGLE_PITCH,
                         width=dims.window_width - TOGGLE_X - 20,
                         height=TOGGLE_PITCH - 2)

        # Buttons
        def press_centre():
            if self.plot_view is not None:
                self.plot_view.centre_on_data()

        def press_settings():
            change_settings(self.z_list_box, self.time_list_box,
                            on_close=self._refresh_plot)

        centre_button = tk.Button(self.frame, text='Centre on data',
                                  command=press_centre)
        centre_button.place(x=dims.x_caption,
                            y=dims.y_extract_field_button + y_offset)

        settings_button = tk.Button(self.frame, text='Settings',
                                    command=press_settings)
        settings_button.place(x=dims.x_caption + 120,
                              y=dims.y_extract_field_button + y_offset)

        # Time stepping, in the row of the buttons above
        self.time_buttons = []
        for text, x, width, command in (
                ('<', 205, 30, lambda: self.step_time(-1)),
                ('Play', 237, 46, self.toggle_play),
                ('>', 285, 30, lambda: self.step_time(1))):
            button = tk.Button(self.frame, text=text, command=command)
            button.place(x=x, y=dims.y_extract_field_button + y_offset,
                         width=width)
            self.time_buttons.append(button)
        self.play_button = self.time_buttons[1]
        self._update_time_buttons()

        # Bind events
        self.var_list_box.bind("<<ComboboxSelected>>",
                               self._on_field_selected)
        self.z_list_box.bind("<<ComboboxSelected>>", self._on_refresh)
        self.time_list_box.bind("<<ComboboxSelected>>", self._on_time_selected)

    def _update_time_buttons(self):
        """Enable the time controls only when there are several times."""
        state = tk.NORMAL if self.time_list_box.size() > 1 else tk.DISABLED
        for button in self.time_buttons:
            button.configure(state=state)
        if state == tk.DISABLED:
            self.stop_play()

    def step_time(self, step):
        """Show the next (or previous) time, wrapping round at the ends."""
        count = self.time_list_box.size()
        if count < 2:
            return
        index = self.time_list_box.current()
        self.time_list_box.current((index + step) % count)
        self._refresh_plot(time_only=True)

    def toggle_play(self):
        """Start or stop stepping forward through the times."""
        if self.play_job is None:
            self.play_button.configure(text='Pause')
            self.play_job = self.frame.after(0, self._play_step)
        else:
            self.stop_play()

    def stop_play(self):
        if self.play_job is not None:
            self.frame.after_cancel(self.play_job)
            self.play_job = None
        self.play_button.configure(text='Play')

    def _play_step(self):
        if self.plot_view is None or not self.plot_view.is_open:
            self.stop_play()
            return
        self.step_time(1)
        # Wait after drawing so a slow plot is not queued behind itself
        self.play_job = self.frame.after(TIME_PLAY_INTERVAL_MS,
                                         self._play_step)

    def _time_clim(self):
        """
        Return the colour limits shared by every time of the selected level,
        so that the colours are comparable as the time changes. None when
        there is only one time or the limits were set in the settings.
        """
        cube = self.cubeinfo.cube
        if (cube is None or settings.vmax is not None
                or self.time_list_box.size() < 2):
            return None
        z_index = self.z_list_box.current()
        key = (id(cube), z_index)
        if key != self.range_key:
            self.range_key, self.time_range = key, None
            if self.cubeinfo.z_name != " " and z_index >= 0:
                cube = cube.extract(iris.Constraint(coord_values={
                    self.cubeinfo.z_name: self.cubeinfo.z_list[z_index]}))
            if cube is not None:
                data = np.ma.masked_invalid(cube.data)
                if data.count() > 0 and data.max() > data.min():
                    self.time_range = [float(data.min()), float(data.max())]
        return self.time_range

    def _set_layer(self, key, flag):
        """Show or hide a layer in this panel's plot."""
        if self.plot_view is not None:
            self.plot_view.set_flag(key, flag)

    def _update_header(self):
        """Show the plot number, and the field when collapsed."""
        text = '\u25b8 ' if self.collapsed else '\u25be '
        text += f'Plot {self.plot_id + 1}'
        if self.collapsed:
            index = self.var_list_box.current()
            if index >= 0:
                text += f' \u2013 {self.var_list_box.get(index)}'
        self.header.configure(text=text)

    def _toggle_collapsed(self, event=None):
        """Hide or show the controls so that more panels fit on screen."""
        self.collapsed = not self.collapsed
        self.frame.configure(
            height=HEADER_HEIGHT if self.collapsed else PANEL_HEIGHT)
        self._update_header()

    def _open_file_dialog(self):
        """Load a NetCDF file for this plot."""
        selected_file = filedialog.askopenfilename(
            parent=self.frame.winfo_toplevel(),
            title='Open NetCDF file',
            initialdir=str(self.file_path.parent),
            filetypes=[('NetCDF files', '*.nc *.nc4 *.cdf'),
                       ('All files', '*')],
        )
        if not selected_file:
            return

        file_path = Path(selected_file)
        try:
            cubelist = iris.load(str(file_path))
        except Exception as error:
            message_box(f'Unable to load {file_path}: {error}')
            return

        var_name_list = get_var_name_list(cubelist)
        if not var_name_list:
            message_box(
                f'No fields with variable names were found in {file_path}')
            return

        self.file_path = file_path
        self.cubelist = cubelist
        self.var_name_list = var_name_list
        self.file_name_box.configure(text=self.file_path.name)
        self.var_list_box.delete(0, tk.END)
        for var_name in self.var_name_list:
            self.var_list_box.insert(tk.END, var_name)
        self.var_list_box.select_set(0)
        self._on_field_selected(None)

    def _on_field_selected(self, event):
        """Extract field when selected from dropdown."""
        try:
            index = self.var_list_box.current()
            if index >= 0:
                field_name = self.var_list_box.get(index)
                if field_name:
                    # Find the cube with this var_name
                    cube = None
                    for c in self.cubelist:
                        if c.var_name == field_name:
                            cube = c
                            break
                    if cube is not None:
                        # Fix and extract
                        fix_cube(cube)
                        self.cubeinfo.reset()
                        self.cubeinfo.insert_cube(cube)
                        self._populate_z_and_time()
                        if self.z_list_box.size() > 0:
                            self.z_list_box.select_set(0)
                        if self.time_list_box.size() > 0:
                            self.time_list_box.select_set(0)
                        self._refresh_plot()
        except Exception as e:
            print(f"Error selecting field: {e}")
            import traceback
            traceback.print_exc()

    def _populate_z_and_time(self):
        """Fill z and time lists based on the extracted cube."""
        try:
            self.z_list_box.delete(0, tk.END)
            self.time_list_box.delete(0, tk.END)

            cube = self.cubeinfo.cube
            if cube is None:
                return

            # Debug: print all coordinates in the cube
            print("DEBUG: Available coordinates:")
            for coord in cube.coords():
                dims = coord.cube_dims(cube)
                is_dim = coord in cube.dim_coords
                print(f"  {coord.name():30} shape={str(coord.shape):15} dims={dims} dim_coord={is_dim}")

            # Find time and z coordinates
            for coord in cube.coords():
                if 'latitude' in coord.name():
                    self.cubeinfo.lat_name = coord.name()
                elif 'longitude' in coord.name():
                    self.cubeinfo.lon_name = coord.name()
                elif 'time' in coord.name():
                    self.cubeinfo.time_name = coord.name()

                    # Is this a regular time coordinate
                    if coord.units.name != 'unknown':
                        self.cubeinfo.regular_time = True
                    else:
                        self.cubeinfo.regular_time = False

                    for point in coord.points:
                        if self.cubeinfo.regular_time:
                            date = coord.units.num2date(point)
                            date_str = date.strftime()
                        else:
                            date_str = str(point)
                        self.time_list_box.insert(tk.END, date_str)
                        self.cubeinfo.insert_time(point)

                    # Auto-select if only one time point
                    if self.time_list_box.size() == 1:
                        self.time_list_box.select_set(0)

            # Look for z/level coordinate - must be 1D and have more than one
            # point, or any 1D coordinate that's not time/lat/lon
            for coord in cube.coords():
                coord_name_lower = coord.name().lower()
                if ('time' not in coord_name_lower and
                    'latitude' not in coord_name_lower and
                    'longitude' not in coord_name_lower):
                    # Check if it's a potential vertical coordinate
                    dims = coord.cube_dims(cube)
                    if len(dims) == 1 and len(coord.points) > 0:
                        # This looks like a vertical/level coordinate
                        self.cubeinfo.z_name = coord.name()
                        for point in coord.points:
                            self.z_list_box.insert(tk.END, str(point))
                            self.cubeinfo.insert_z(point)
                        # Auto-select if only one z point
                        if self.z_list_box.size() == 1:
                            self.z_list_box.select_set(0)
                        # Only use the first suitable coordinate as z
                        break

            # Store cube info for later use
            self.cubeinfo.name = cube.name()
            self.cubeinfo.var_name = cube.var_name
            self._update_time_buttons()
        except Exception as e:
            print(f"Error populating z and time: {e}")
            import traceback
            traceback.print_exc()

    def _on_refresh(self, event):
        """Refresh plot when time/level changes."""
        self._refresh_plot()

    def _on_time_selected(self, event):
        self._refresh_plot(time_only=True)

    def _refresh_plot(self, time_only=False):
        """
        Update the plot based on current selections. With time_only the
        values are swapped into the existing plot where possible.
        """
        if self.plot_view is None or not self.plot_view.is_open:
            return

        try:
            reduced = self._reduce_cube()
            if reduced is not None:
                time_clim = self._time_clim()
                if time_only and self.plot_view.update_values(
                        *reduced, time_clim):
                    return
                self.plot_view.update(
                    *reduced,
                    lat_name=self.cubeinfo.lat_name,
                    lon_name=self.cubeinfo.lon_name,
                    time_clim=time_clim,
                )
            else:
                print("WARNING: _reduce_cube returned None")
        except Exception as e:
            print(f"Error updating plot: {e}")
            import traceback
            traceback.print_exc()
            message_box(f"Error plotting: {str(e)}")

    def _reduce_cube(self):
        """
        Reduce the extracted cube to its horizontal dimensions for the
        selected time and level.
        """
        if self.cubeinfo.cube is None:
            return None

        self.cubeinfo.selected_time = None
        self.cubeinfo.selected_z = None

        toplot_cube = self.cubeinfo.cube.copy()
        

        # Constrain by time
        if self.cubeinfo.time_name != " ":
            time_index = self.time_list_box.current()
            # If no explicit selection but time dimension exists, skip
            # (data should have only 1 time point or already constrained)
            if time_index >= 0:
                time_point = self.cubeinfo.time_list[time_index]
                self.cubeinfo.selected_time = time_point
                if self.cubeinfo.regular_time:
                    time_units = toplot_cube.coord(
                        self.cubeinfo.time_name).units
                    time_point = time_units.num2date(time_point)
                    self.cubeinfo.selected_time = time_point
                time_constraint = iris.Constraint(
                    coord_values={self.cubeinfo.time_name: time_point})
                toplot_cube = toplot_cube.extract(time_constraint)

        # Constrain by the z dimension so the data matches the horizontal
        # mesh before it is passed to GeoVista.
        if toplot_cube is not None and self.cubeinfo.z_name != " ":
            z_index = self.z_list_box.current()
            if z_index >= 0:
                z_point = self.cubeinfo.z_list[z_index]
                self.cubeinfo.selected_z = z_point
                z_constraint = iris.Constraint(
                    coord_values={self.cubeinfo.z_name: z_point})
                toplot_cube = toplot_cube.extract(z_constraint)
                if toplot_cube is None:
                    message_box(
                        'The selected level does not match any data')
                    return None

        if toplot_cube is None:
            return None

        # Remove the selected z coordinate after reducing the data to one
        # level.
        try:
            if self.cubeinfo.z_name != " ":
                toplot_cube.remove_coord(self.cubeinfo.z_name)
        except Exception:
            pass

        # Clean up any other auxiliary coordinates
        coords_to_remove = []
        for coord in toplot_cube.coords():
            coord_name = coord.name().lower()
            aux_names = ['full_level', 'half_level', 'full_height',
                         'half_height']
            if any(x in coord_name for x in aux_names):
                coords_to_remove.append(coord)

        for coord in coords_to_remove:
            try:
                toplot_cube.remove_coord(coord)
            except Exception:
                pass

        # Build title
        title = self.cubeinfo.name
        if self.cubeinfo.selected_z is not None:
            title = title + '\n' + self.cubeinfo.z_name + " = " + str(
                self.cubeinfo.selected_z)
        if self.cubeinfo.selected_time is not None:
            if self.cubeinfo.regular_time:
                title = title + '\n' + str(self.cubeinfo.selected_time)
            else:
                title = title + '\n' + self.cubeinfo.time_name + " = " + str(
                    self.cubeinfo.selected_time)

        return (toplot_cube, title)

    def _close(self):
        """Close this plot and remove its control panel."""
        self.stop_play()
        if self.on_close is not None:
            self.on_close(self.plot_id)


class PlotViewManager:
    """Manage multiple independent plot views with optional sync controls."""

    def __init__(self, host_frame, single_window, on_fallback, cubelist,
                 var_name_list, file_path):
        self.host_frame = host_frame
        self.single_window = single_window
        self.on_fallback = on_fallback
        self.cubelist = cubelist
        self.var_name_list = var_name_list
        self.file_path = Path(file_path)
        self.plots = []
        self.control_panels = []
        self.sync_rotation = False
        self.sync_zoom = False
        self.syncing = False
        self.spin_axis = None
        self.spin_speed = 0.0
        self.spin_time = None
        self.plot_container = None

    def add_plot(self):
        """Create a new plot view with its control panel."""
        # Create plot container if needed
        if self.plot_container is None:
            self.plot_container = tk.Frame(self.host_frame, bg='#fdf7ed')
            self.plot_container.pack(side=tk.RIGHT, fill=tk.BOTH,
                                     expand=True)

        # Create a frame for this plot's subplot
        plot_frame = tk.Frame(self.plot_container, bg='#fdf7ed')
        plot_frame.pack(side=tk.TOP, fill=tk.BOTH, expand=True,
                        padx=5, pady=5)

        plot_view = PlotView(plot_frame, lambda: None)
        plot_view.camera_callback = self.sync_cameras
        plot_view.drag_callback = self.drag_changed
        self.plots.append(plot_view)

        return plot_view

    def add_control_panel(self, control_frame):
        """Create and add a control panel for the last added plot."""
        if not self.plots:
            return None
        plot_id = len(self.plots) - 1
        control_panel = ControlPanel(control_frame, self.cubelist,
                                     self.var_name_list, plot_id,
                                     self.file_path)
        control_panel.plot_view = self.plots[plot_id]
        self.control_panels.append(control_panel)
        return control_panel

    def drag_changed(self, source, dragging, zooming):
        """
        Lower the detail of the plots that follow the source. Rotation also
        hides the relief texture when rotation is synced, but zooming doesn't.
        """
        if dragging and not (self.sync_rotation or self.sync_zoom):
            return
        hide_relief = self.sync_rotation and not zooming
        for plot in self.plots:
            plot.set_dragging(dragging, hide_relief)

    def set_spin(self, axis, speed):
        """Spin the plots about an Earth axis at speed degrees per second."""
        was_spinning = self.spin_axis is not None
        self.spin_axis = None if axis is None else np.array(axis)
        self.spin_speed = speed
        self.spin_time = None
        if was_spinning and axis is None:
            for plot in self.plots:
                plot.set_dragging(False)

    def spin_step(self):
        """Advance the spin by the time elapsed since the last step."""
        if self.spin_axis is None:
            return
        now = time.monotonic()
        previous, self.spin_time = self.spin_time, now
        open_plots = [plot for plot in self.plots if plot.is_open]
        if previous is None or any(plot.interacting for plot in open_plots):
            return
        angle = self.spin_speed * min(now - previous, MAX_SPIN_STEP_SECONDS)
        self.syncing = True
        try:
            for plot in open_plots:
                if not plot.low_detail:
                    plot.set_dragging(True, hide_relief=False)
                plot.rotate_about(self.spin_axis, angle)
            for plot in open_plots:
                plot.synced_state = plot.get_camera_state()
        finally:
            self.syncing = False

    def sync_cameras(self):
        """
        Copy a camera change made in one plot to the others. Rotation
        covers the view direction and zoom covers the distance and view angle.
        Called whenever a camera changes, so the plots follow live during
        a drag, and regularly from Tk as a fallback.
        """
        if self.syncing:
            return
        self.syncing = True
        try:
            self.copy_camera_changes()
        finally:
            self.syncing = False

    def copy_camera_changes(self):
        open_plots = [plot for plot in self.plots if plot.is_open]
        source = None
        for plot in open_plots:
            state = plot.get_camera_state()
            if plot.synced_state is not None and not np.allclose(
                    state, plot.synced_state):
                source = plot
                break
            plot.synced_state = state

        if source is not None and (self.sync_rotation or self.sync_zoom):
            for plot in open_plots:
                if plot is not source:
                    plot.copy_camera(source, self.sync_rotation,
                                     self.sync_zoom)
        for plot in open_plots:
            plot.synced_state = plot.get_camera_state()

    def close_all(self):
        """Close all plot views."""
        for plot in self.plots:
            plot.close()
        self.plots.clear()
        self.control_panels.clear()

    def remove_plot(self, plot_id):
        """Remove a specific plot and its control panel by ID."""
        if plot_id < 0 or plot_id >= len(self.plots):
            return

        # Close the plot view
        if plot_id < len(self.plots):
            self.plots[plot_id].close()

        # Destroy the control panel frame
        if plot_id < len(self.control_panels):
            self.control_panels[plot_id].frame.destroy()

        # Remove from lists
        if plot_id < len(self.plots):
            del self.plots[plot_id]
        if plot_id < len(self.control_panels):
            del self.control_panels[plot_id]


def reduce_cube(z_list_box, time_list_box):
    """
    Reduce the extracted cube to its horizontal dimensions for the selected
    time and level. Returns the cube and the plot title, or None if the cube
    cannot be plotted.
    """
    if cubeinfo.cube is None:
        message_box('You need to extract a field before\nyou can plot it')
        return None

    # Run some constraints to reduce the cube down to just lats and lons
    toplot_cube = run_constraints(cubeinfo.cube, z_list_box, time_list_box)
    if toplot_cube is None:
        message_box('The selected time and level do not match any data')
        return None

    # Check that the only remaining coordinates are latitudes and longitudes
    if check_remaining_coords(toplot_cube) > 0:
        return None

    title = cubeinfo.name
    if cubeinfo.selected_z is not None:
        title = title + '\n' + cubeinfo.z_name + " = " + str(
            cubeinfo.selected_z)
    if cubeinfo.selected_time is not None:
        if cubeinfo.regular_time:
            title = title + '\n' + str(cubeinfo.selected_time)
        else:
            title = title + '\n' + cubeinfo.time_name + " = " + str(
                cubeinfo.selected_time)
    return toplot_cube, title


class PlotView:
    """
    A single plot that is updated in place when the field, time, level or
    settings change. The plot is embedded in the host frame where the
    windowing system allows it, otherwise it is a separate window. The
    toggle states and camera survive updates.
    """

    TOGGLES = (('mesh', 'Grid Cells', True), ('field', 'Field Data', True),
               ('relief', 'Relief', True), ('coast', 'Coastlines', True),
               ('graticule', 'Graticule', True))

    def __init__(self, host, on_separate):
        """
        host is the Tk frame to embed in (None for a separate window), and
        on_separate is called if embedding turns out not to be possible.
        """
        self.host = host
        self.on_separate = on_separate
        self.plotter = None
        self.flags = {key: value for key, _, value in self.TOGGLES}
        self.panels = {}
        self.mesh_actor = None
        self.field_actor = None
        self.extent = None
        self.graticule_actors = ()
        self.graticule_labels = None
        self.bar_title = ''
        self.coastlines = None
        self.relief = None
        self.opaque_baselayer = None
        self.embedded = False
        self.camera_elevation = 0
        self.camera_azimuth = 0
        self.camera_zoom = 1
        self.synced_state = None
        self.field_title = ''
        self.interacting = False
        self.camera_callback = None
        self.render_pending = False
        self.dragging = False
        self.low_detail = False
        self.multisamples = 0
        self.last_wheel = 0.0
        self.right_down = False
        self.zooming = False
        self.settle_at = None
        self.full_datasets = {}
        self.thin_datasets = {}
        self.thin_stale = False
        self.field_key = None
        self.drag_callback = None

    @property
    def is_open(self):
        plotter = self.plotter
        return (plotter is not None and not plotter._closed
                and plotter.render_window is not None)

    def open(self, title='Ploterator'):
        """Create the plotter, embedding it in the host frame if possible."""
        self.embedded = False
        plotter = gv.GeoPlotter()
        if self.host is not None:
            try:
                self.host.update()
                render_window = plotter.render_window
                if 'XOpenGL' not in render_window.GetClassName():
                    raise RuntimeError('Embedding needs an X11 window')
                render_window.SetParentInfo(str(self.host.winfo_id()))
                render_window.SetSize(self.host.winfo_width(),
                                      self.host.winfo_height())
                self.embedded = True
            except Exception:
                plotter.close()
                self.host = None
                self.on_separate()
                plotter = gv.GeoPlotter()
        self.plotter = plotter
        self.build_layers()
        plotter.set_background('#fdf7ed')
        plotter.show(title=title, auto_close=False, interactive_update=True)
        plotter.camera.AddObserver('ModifiedEvent', self.camera_modified)
        # Render once per Tk tick rather than once per mouse event, so the
        # frame rate does not depend on how fast the cursor moves.
        plotter.iren.interactor.SetEnableRender(False)
        for event in ('InteractionEvent', 'LeftButtonPressEvent',
                      'LeftButtonReleaseEvent', 'MiddleButtonPressEvent',
                      'MiddleButtonReleaseEvent', 'RightButtonPressEvent',
                      'RightButtonReleaseEvent', 'MouseWheelForwardEvent',
                      'MouseWheelBackwardEvent', 'ExposeEvent',
                      'ConfigureEvent'):
            plotter.iren.add_observer(event, self.request_render)
        for event in ('MouseWheelForwardEvent', 'MouseWheelBackwardEvent'):
            # A higher priority runs before the interaction style's handler
            plotter.iren.interactor.AddObserver(event, self.wheel_turned, 1.0)
        plotter.iren.interactor.AddObserver(
            'RightButtonPressEvent', lambda *_: self.right_button(True), 1.0)
        plotter.iren.interactor.AddObserver(
            'RightButtonReleaseEvent', lambda *_: self.right_button(False),
            1.0)
        plotter.iren.add_observer('StartInteractionEvent',
                                  lambda *_: self.drag_changed(True))
        plotter.iren.add_observer('EndInteractionEvent',
                                  lambda *_: self.drag_changed(False))
        if self.embedded:
            self.host.bind('<Configure>', self.resize)
            self.resize()

    def request_render(self, *_):
        self.render_pending = True

    def camera_modified(self, *_):
        self.render_pending = True
        if self.camera_callback is not None and self.is_open:
            self.camera_callback()

    def thin(self, dataset):
        """Return a copy keeping every n-th cell, or None if it is small."""
        if dataset.n_cells <= LOW_DETAIL_CELLS:
            return None
        stride = -(-dataset.n_cells // LOW_DETAIL_CELLS)
        return dataset.extract_cells(np.arange(0, dataset.n_cells, stride))

    def set_low_detail(self, low_detail):
        """Swap the data layers for thinned copies while the view moves."""
        if low_detail == self.low_detail or not self.is_open:
            return
        self.low_detail = low_detail
        # Multisampling is the largest share of the cost on software OpenGL
        render_window = self.plotter.render_window
        if low_detail:
            self.multisamples = render_window.GetMultiSamples()
            render_window.SetMultiSamples(0)
        else:
            render_window.SetMultiSamples(self.multisamples)
        if low_detail and self.thin_stale:
            self.refresh_thin_field()
        datasets = self.thin_datasets if low_detail else self.full_datasets
        for actor, dataset in datasets.items():
            actor.mapper.dataset = dataset
        self.render_pending = True

    def wheel_turned(self, *_):
        self.last_wheel = time.monotonic()

    def right_button(self, pressed):
        self.right_down = pressed

    def drag_changed(self, dragging):
        self.interacting = dragging
        if dragging:
            self.settle_at = None
            self.zooming = (self.right_down
                            or time.monotonic() - self.last_wheel < 0.1)
        elif time.monotonic() - self.last_wheel < 0.1:
            self.settle_at = time.monotonic() + WHEEL_SETTLE_SECONDS
            return
        self.apply_drag(dragging)

    def apply_drag(self, dragging):
        self.set_low_detail(dragging)
        if self.drag_callback is not None:
            self.drag_callback(self, dragging, self.zooming)

    def set_dragging(self, dragging, hide_relief=True):
        if self.is_open:
            self.dragging = dragging and hide_relief
            self.set_low_detail(dragging)
            self.apply_flags()
            self.render_pending = True

    def build_layers(self):
        plotter = self.plotter
        # Added first so that they are drawn beneath the annotations
        for name in PANEL_NAMES:
            mapper = vtkPolyDataMapper2D()
            actor = vtkActor2D()
            actor.SetMapper(mapper)
            actor.GetProperty().SetColor(1.0, 1.0, 1.0)
            actor.GetProperty().SetOpacity(PANEL_OPACITY)
            actor.SetVisibility(False)
            plotter.renderer.AddActor2D(actor)
            self.panels[name] = actor
        self.coastlines = plotter.add_coastlines(
            resolution="110m", color="black", opacity=1.0)

        # Without relief an opaque layer stops the far side of the globe
        # showing through the data.
        self.relief = plotter.add_base_layer(texture=relief_texture(),
                                             zlevel=-2)
        self.opaque_baselayer = plotter.add_base_layer(color="lightsteelblue")
        plotter.add_axes()
        self.set_graticule()

        self.apply_flags()
        self.scale_fonts()

    def apply_flags(self):
        flags = self.flags
        if self.mesh_actor is not None:
            self.mesh_actor.SetVisibility(flags['mesh'])
        if self.field_actor is not None:
            self.field_actor.SetVisibility(flags['field'])
        # The relief texture is slow to redraw, so it is hidden while dragging
        show_relief = flags['relief'] and not self.dragging
        self.relief.SetVisibility(show_relief)
        self.opaque_baselayer.SetVisibility(not show_relief)
        self.coastlines.prop.color = 'white' if flags['relief'] else 'black'
        self.coastlines.SetVisibility(flags['coast'])
        for actor in self.graticule_actors:
            actor.SetVisibility(flags['graticule'])

    def set_flag(self, key, flag):
        self.flags[key] = bool(flag)
        if self.is_open:
            self.apply_flags()
            self.render_pending = True

    def resize(self, event=None):
        """Fit the plot to the host frame and re-scale its text."""
        if not self.is_open or not self.embedded:
            return
        width, height = self.host.winfo_width(), self.host.winfo_height()
        render_window = self.plotter.render_window
        if width < 2 or height < 2:
            return
        render_window.SetSize(width, height)
        self.scale_fonts()
        self.plotter.render()

    def set_graticule(self):
        """Draw the graticule once, with the same spacing as EaveViewer."""
        if self.graticule_actors:
            return

        # The plotter does not return its actors so find the ones added.
        before = {id(actor) for actor in self.plotter.renderer.actors.values()}
        mesh_args = {"color": "#ff8c00", "line_width": 1.0,
                     "pickable": False}
        self.plotter.add_meridians(
            step=GRATICULE_MERIDIAN_STEP, zlevel=GRATICULE_ZLEVEL,
            show_labels=False, mesh_args=mesh_args.copy())
        self.plotter.add_parallels(
            step=GRATICULE_PARALLEL_STEP, zlevel=GRATICULE_ZLEVEL,
            show_labels=False, mesh_args=mesh_args.copy())
        self.add_graticule_labels()
        self.graticule_actors = tuple(
            actor for actor in self.plotter.renderer.actors.values()
            if id(actor) not in before)

    def add_graticule_labels(self):
        """Label the meridians along the equator band and the parallels."""
        meridians = np.arange(-180.0, 180.0, GRATICULE_MERIDIAN_STEP)
        parallels = np.arange(-60.0, 61.0, GRATICULE_PARALLEL_STEP)
        parallel_lons = np.arange(-135.0, 180.0, 90.0)
        lons = np.concatenate((meridians, np.tile(parallel_lons,
                                                  parallels.size)))
        lats = np.concatenate((np.full(meridians.size, -15.0),
                               np.repeat(parallels, parallel_lons.size)))
        labels = create_meridian_labels(meridians.tolist())
        labels.extend(label for label in
                      create_parallel_labels(parallels.tolist())
                      for _ in parallel_lons)
        self.graticule_labels = self.plotter.add_point_labels(
            to_cartesian(lons, lats, zlevel=GRATICULE_ZLEVEL), labels,
            font_size=GRATICULE_FONT_SIZE, text_color="black", shape=True,
            shape_color="white", shape_opacity=0.75, show_points=False,
            always_visible=True, pickable=False, reset_camera=False,
            render=False)
        # Show a label only while its point faces the camera. The anchor of
        # each label is its position on the sphere, so it doubles as the
        # surface normal; this needs no depth buffer, so it cannot flicker.
        self.graticule_labels.GetMapper().SetPositionsAsNormals(True)

    def update(self, cube, title, lat_name, lon_name, time_clim=None):
        """Show the cube in the existing plot, opening it if necessary."""
        if not self.is_open:
            self.open(cube.name())
        plotter = self.plotter

        mesh_to_plot, mesh, plot_as_points = build_meshes(
            cube, lat_name, lon_name)
        self.extent = view_extent(cube.coord(lat_name).points,
                                  cube.coord(lon_name).points)

        # Replace the data layers only, so the camera and toggles are kept.
        for actor in (self.mesh_actor, self.field_actor):
            if actor is not None:
                plotter.remove_actor(actor, render=False)
        for scalar_bar in list(plotter.scalar_bars.keys()):
            plotter.remove_scalar_bar(scalar_bar, render=False)

        self.mesh_actor = plotter.add_mesh(
            mesh_to_plot, show_edges=True, style="wireframe", color="grey",
            edge_color="grey", opacity=1.0, line_width=0.01, zlevel=6,
            reset_camera=False, render=False)

        clim = None
        if settings.vmax is not None:
            clim = [settings.vmin, settings.vmax]
        elif time_clim is not None:
            clim = list(time_clim)
        colormap = settings.cmap_list[settings.cmap_index]
        # The bar title is drawn separately so it can clear the bar labels
        scalar_bar_args = {'color': 'black', 'title': ' ', 'render': False}
        self.bar_title = bar_units(cube)
        if plot_as_points:
            # Edge data is drawn at the edge mid-points so that the values
            # are not interpolated or moved.
            self.field_actor = plotter.add_mesh(
                mesh, cmap=colormap, clim=clim, style='points',
                point_size=POINT_SIZE, render_points_as_spheres=True,
                lighting=False, scalar_bar_args=scalar_bar_args,
                reset_camera=False, render=False)
        else:
            self.field_actor = plotter.add_mesh(
                mesh, cmap=colormap, clim=clim, lighting=settings.lighting,
                scalar_bar_args=scalar_bar_args, reset_camera=False,
                render=False)

        # Size the new labels before anything can draw them at the default
        self.field_title = title
        self.field_key = self.make_field_key(cube, clim)
        self.thin_stale = False
        self.scale_fonts()

        self.full_datasets = {self.mesh_actor: mesh_to_plot,
                              self.field_actor: mesh}
        self.thin_datasets = {
            actor: thinned for actor, dataset in self.full_datasets.items()
            if (thinned := self.thin(dataset)) is not None}
        if not plot_as_points:
            # Cells facing away from the camera are hidden by the globe
            self.field_actor.prop.culling = 'back'
        if self.low_detail:
            for actor, dataset in self.thin_datasets.items():
                actor.mapper.dataset = dataset

        self.apply_flags()

        plotter.render()

    def make_field_key(self, cube, clim):
        """Identify what a plot was built from, so new values can reuse it."""
        if cube.mesh is None:
            return None
        return (id(cube.mesh), cube.location, cube.name(),
                settings.cmap_index, settings.lighting,
                tuple(clim) if clim else None)

    def refresh_thin_field(self):
        thinned = self.thin(self.full_datasets[self.field_actor])
        if thinned is not None:
            self.thin_datasets[self.field_actor] = thinned
        self.thin_stale = False

    def update_values(self, cube, title, clim):
        """
        Replace the values of the plotted field in place, which avoids
        rebuilding the geometry. Returns False if the plot has to be rebuilt.
        """
        if (not self.is_open or self.field_key is None
                or self.field_key != self.make_field_key(cube, clim)):
            return False
        name = cube.name()
        mesh = self.full_datasets[self.field_actor]
        data = np.ma.filled(np.ma.asarray(cube.data).astype(float), np.nan)
        for arrays in (mesh.cell_data, mesh.point_data):
            if name in arrays and len(arrays[name]) == data.size:
                arrays[name] = data.ravel()
                break
        else:
            return False
        mesh.Modified()
        self.field_title = title
        if self.field_actor in self.thin_datasets:
            self.thin_stale = True
            if self.low_detail:
                self.refresh_thin_field()
                self.field_actor.mapper.dataset = self.thin_datasets[
                    self.field_actor]
        self.scale_fonts()
        self.plotter.render()
        return True

    def scale_fonts(self):
        """Scale the labels with the plot window so they stay in proportion."""
        if not self.is_open:
            return
        width, height = self.plotter.window_size
        scale = min(max(min(width / PLOT_WIDTH, height / PLOT_HEIGHT),
                        MIN_FONT_SCALE), MAX_FONT_SCALE)

        def size(base):
            return max(round(base * scale), MIN_FONT_SIZE)

        if self.field_title:
            # Placed in pixels because a corner annotation shrinks its text
            # to fit the plot, so the size would depend on the line count.
            self.plotter.add_text(
                self.field_title, name='title', shadow=True, color='black',
                font_size=size(TOGGLE_FONT_SIZE) + TITLE_FONT_OFFSET,
                position=(width - TITLE_MARGIN, height - TITLE_MARGIN),
                render=False)
            title = self.plotter.renderer.actors['title']
            title.prop.font_size = size(TOGGLE_FONT_SIZE) + TITLE_FONT_OFFSET
            title.prop.justification_horizontal = 'right'
            title.prop.justification_vertical = 'top'
            title.prop.SetLineSpacing(TITLE_LINE_SPACING)
            self.place_panel('title', self.text_bounds(title))
        else:
            self.place_panel('title', None)
        label_font = size(TOGGLE_FONT_SIZE)
        if self.graticule_labels is not None:
            hierarchy = self.graticule_labels.GetMapper().GetInputConnection(
                0, 0).GetProducer()
            hierarchy.GetTextProperty().SetFontSize(size(GRATICULE_FONT_SIZE))
        axes = self.plotter.renderer.axes_widget
        axes_bottom = None
        if axes is not None:
            x_min, y_min, x_max, y_max = axes.GetViewport()
            # The arrows meet at the centre of the viewport, whichever way
            # they point, so a circle there always encloses the icon.
            x_centre = (x_min + x_max) / 2 * width
            y_centre = (y_min + y_max) / 2 * height
            half = AXES_RADIUS * min((x_max - x_min) * width,
                                     (y_max - y_min) * height)
            axes_bottom = y_centre - half
            self.place_panel('axes', (x_centre - half, y_centre - half,
                                      x_centre + half, y_centre + half),
                             0, half)
        else:
            self.place_panel('axes', None)
        self.place_panel('colour_bar', None)
        for scalar_bar in self.plotter.scalar_bars.values():
            scalar_bar.GetLabelTextProperty().SetFontSize(label_font)
            bar_height = scalar_bar.GetPosition2()[1]
            overhang = label_font * LABEL_OVERHANG_FACTOR
            # The box ends level with the title box on the right and the
            # axes circle at the bottom, with the bar centred inside it.
            box_left = BAR_BOX_LEFT * width
            box_right = width - TITLE_MARGIN - PANEL_PADDING
            box_bottom = PANEL_PADDING
            if axes_bottom is not None:
                box_bottom = axes_bottom
            x_position = (box_left + overhang) / width
            bar_width = (box_right - box_left - 2 * overhang) / width
            y_position = (box_bottom + PANEL_PADDING * scale / 2) / height
            scalar_bar.SetPosition(x_position, y_position)
            scalar_bar.SetPosition2(bar_width, bar_height)
            bar_top = (y_position + scalar_bar.GetBarRatio() * bar_height
                       ) * height
            self.plotter.add_text(
                self.bar_title or ' ', name='bar_title', color='black',
                font_size=label_font,
                position=(round((x_position + bar_width / 2) * width),
                          round(bar_top + label_font * LABEL_HEIGHT_FACTOR
                                + SCALAR_BAR_TITLE_GAP * scale)),
                render=False)
            bar_title = self.plotter.renderer.actors['bar_title']
            bar_title.prop.font_size = label_font
            bar_title.prop.justification_horizontal = 'center'
            top = bar_top + label_font * LABEL_HEIGHT_FACTOR
            if self.bar_title:
                top = self.text_bounds(bar_title)[3]
            self.place_panel('colour_bar', (
                box_left, box_bottom, box_right, top))

    def text_bounds(self, actor):
        """Return the display bounds (x0, y0, x1, y1) of a text actor."""
        bounds = [0.0] * 4
        actor.GetBoundingBox(self.plotter.renderer, bounds)
        x_position, y_position = actor.GetPosition()
        return (x_position + bounds[0], y_position + bounds[2],
                x_position + bounds[1], y_position + bounds[3])

    def place_panel(self, name, bounds, padding=PANEL_PADDING,
                    radius=PANEL_RADIUS):
        """Show a translucent rounded box around bounds, or hide it."""
        actor = self.panels.get(name)
        if actor is None:
            return
        actor.SetVisibility(bounds is not None)
        if bounds is None:
            return
        x_min, y_min, x_max, y_max = bounds
        actor.GetMapper().SetInputData(rounded_rectangle(
            x_min - padding, y_min - padding, x_max + padding,
            y_max + padding, radius))

    def get_camera_state(self):
        """Return the camera position, focal point, up vector and view angle."""
        camera = self.plotter.camera
        return np.array([*camera.position, *camera.focal_point, *camera.up,
                         camera.view_angle])

    def copy_camera(self, source, rotation, zoom):
        """Follow the rotation and/or zoom of the source plot's camera."""
        if not self.is_open:
            return
        camera = self.plotter.camera
        source_camera = source.plotter.camera

        def direction_and_distance(cam):
            offset = np.array(cam.position) - np.array(cam.focal_point)
            distance = np.linalg.norm(offset)
            return offset / distance, distance

        direction, distance = direction_and_distance(camera)
        source_direction, source_distance = direction_and_distance(
            source_camera)
        if rotation:
            direction = source_direction
            camera.up = source_camera.up
        if zoom:
            distance = source_distance
            camera.view_angle = source_camera.view_angle
        camera.position = np.array(camera.focal_point) + direction * distance
        self.render_pending = True

    def rotate_about(self, axis, degrees):
        """Orbit the camera about a world axis through the Earth's centre."""
        if not self.is_open:
            return
        radians = np.deg2rad(degrees)
        cos, sin = np.cos(radians), np.sin(radians)

        def rotate(vector):
            vector = np.array(vector)
            return (vector * cos + np.cross(axis, vector) * sin
                    + axis * np.dot(axis, vector) * (1.0 - cos))

        camera = self.plotter.camera
        camera.position = rotate(camera.position)
        camera.focal_point = rotate(camera.focal_point)
        camera.up = rotate(camera.up)
        self.render_pending = True

    def centre_on_data(self):
        """Point the camera at the plotted data and zoom to fit it."""
        if not self.is_open or self.extent is None:
            return
        lat_centre, lon_centre, extent = self.extent
        plotter = self.plotter
        plotter.camera_position = 'yz'
        plotter.camera.elevation = lat_centre
        plotter.camera.azimuth = lon_centre
        plotter.camera.zoom(min(max(160.0 / max(extent, 1.0), 1.0), 50.0))
        plotter.render()

    def pump(self):
        """Process the plot window events. Called regularly from Tk."""
        if self.is_open:
            try:
                self.plotter.iren.process_events()
                if (self.settle_at is not None
                        and time.monotonic() >= self.settle_at):
                    self.settle_at = None
                    self.apply_drag(False)
                if self.render_pending:
                    # Camera changes arrive several times per mouse event, so
                    # render once per tick instead of once per change.
                    self.render_pending = False
                    self.plotter.renderer.reset_camera_clipping_range()
                    self.plotter.render()
            except Exception:
                self.close()

    def close(self):
        plotter, self.plotter = self.plotter, None
        if self.host is not None:
            self.host.unbind('<Configure>')
        if plotter is not None and not plotter._closed:
            try:
                plotter.close()
            except Exception:
                pass


# Set min and max to range of extracted field
def set_to_range(min_box, max_box, z_list_box, time_list_box):
    # Get the cube
    if cubeinfo.cube is None:
        message_box(
            'You need to extract a field before\nyou can set min and max '
            'values')
        return
    toplot_cube = cubeinfo.cube

    # Run some constraints to reduce the cube down to just lats and lons
    toplot_cube = run_constraints(toplot_cube, z_list_box, time_list_box)

    # Get the max and min of the data
    data = toplot_cube.data
    settings.vmax = np.ma.max(data)
    settings.vmin = np.ma.min(data)

    # Fill in the text boxes
    min_str = '{0:10.3g}'.format(settings.vmin)
    min_box.delete(0, tk.END)
    min_box.insert(0, min_str)
    max_str = '{0:10.3g}'.format(settings.vmax)
    max_box.delete(0, tk.END)
    max_box.insert(0, max_str)


# Set min and max to auto
def set_to_auto(min_box, max_box):
    min_box.delete(0, tk.END)
    min_box.insert(0, 'auto')
    settings.vmin = None
    max_box.delete(0, tk.END)
    max_box.insert(0, 'auto')
    settings.vmax = None


def lodging_min_max(min_box, max_box):
    set_to_auto = False

    min_str = min_box.get()
    max_str = max_box.get()

    if min_str.lower() == 'auto' or max_str.lower() == 'auto':
        set_to_auto = True

    if not set_to_auto:
        try:
            settings.vmin = float(min_str)
        except (ValueError, OverflowError):
            print(
                'ERROR: Unable to convert min_box to float. Reverting to '
                'auto.')
            set_to_auto = True
        try:
            settings.vmax = float(max_str)
        except (ValueError, OverflowError):
            print(
                'ERROR: Unable to convert max_box to float. Reverting to '
                'auto.')
            set_to_auto = True

    if set_to_auto:
        settings.vmin = None
        settings.vmax = None


# Change settings
def change_settings(z_list_box, time_list_box, on_close=None):
    # Make the window
    settings_window = tk.Toplevel()
    settings_window.title('Settings')
    settings_window.option_add("*font", "lucida 10")
    settings_window.configure(bg='#bbbdbf')

    # Add some labels
    min_label = tk.Label(settings_window, text="Minimum\ncolourbar value")
    min_label.grid(row=0, column=0, sticky=tk.E, pady=2, padx=2)
    max_label = tk.Label(settings_window, text="Maximum\ncolourbar value")
    max_label.grid(row=1, column=0, sticky=tk.E, pady=2, padx=2)
    cmap_label = tk.Label(settings_window, text="Colour map")
    cmap_label.grid(row=2, column=0, sticky=tk.E, pady=2, padx=2)
    light_label = tk.Label(settings_window, text="Show light and shade")
    light_label.grid(row=3, column=0, sticky=tk.E, pady=2, padx=2)

    # Add a text boxes for the min
    min_box = tk.Entry(settings_window)
    min_box.grid(row=0, column=1, sticky=tk.W, pady=2, padx=2)
    if settings.vmin is not None:
        min_str = '{0:10.3g}'.format(settings.vmin)
    else:
        min_str = 'auto'
    min_box.insert(0, min_str)

    # Add a text boxes for the max
    max_box = tk.Entry(settings_window)
    max_box.grid(row=1, column=1, sticky=tk.W, pady=2, padx=2)
    if settings.vmax is not None:
        max_str = '{0:10.3g}'.format(settings.vmax)
    else:
        max_str = 'auto'
    max_box.insert(0, max_str)

    # Add a list for the colour maps
    cmap_box = tk.Listbox(settings_window, selectmode=tk.SINGLE)
    cmap_box.grid(row=2, column=1, sticky=tk.W, pady=2, padx=2)
    for cmap in settings.cmap_list:
        cmap_box.insert(tk.END, cmap)
    cmap_box.select_set(settings.cmap_index)

    def click_listbox(event):
        if len(cmap_box.curselection()) > 0:
            settings.cmap_index = cmap_box.curselection()[0]

    cmap_box.event_generate("<<ListboxSelect>>")
    cmap_box.bind("<<ListboxSelect>>", click_listbox)

    # Add a tick box for the lighting
    def checkbutton_clicked():
        settings.lighting = lighting_tk.get()

    lighting_tk = tk.BooleanVar(master=settings_window)
    lighting_tk.set(settings.lighting)
    lighting_checkbox = tk.Checkbutton(settings_window, variable=lighting_tk,
                                       command=checkbutton_clicked)
    lighting_checkbox.grid(row=3, column=1, sticky=tk.W, pady=2, padx=2)

    # Add a button for lodging the min and max values for plotting
    def press_button():
        lodging_min_max(min_box, max_box)

    lodging_button = tk.Button(settings_window,
                               text='Lodge min/max\nfor plots',
                               command=press_button)
    lodging_button.grid(row=0, column=2, sticky=tk.W, pady=2, padx=2)

    # Add a button for setting the min and max values to auto
    def press_button():
        set_to_auto(min_box, max_box)

    auto_button = tk.Button(settings_window, text='Set min/max\nto auto',
                            command=press_button)
    auto_button.grid(row=1, column=2, sticky=tk.W, pady=2, padx=2)

    # Add a button for setting the min and max values to the range of the
    # extracted field
    def press_button():
        set_to_range(min_box, max_box, z_list_box, time_list_box)

    range_button = tk.Button(settings_window,
                             text='Set min/max\nto range of\nextracted field',
                             command=press_button)
    range_button.grid(row=2, column=2, sticky=tk.W, pady=2, padx=2)

    # Add a button for closing this window
    def on_closing():
        lodging_min_max(min_box, max_box)
        settings_window.destroy()
        if on_close is not None:
            on_close()

    close_button = tk.Button(settings_window, text='Close', command=on_closing)
    close_button.grid(row=3, column=2, sticky=tk.W)

    settings_window.protocol("WM_DELETE_WINDOW", on_closing)


class Dropdown(ttk.Combobox):
    """
    A read-only drop down box with the few list box methods that the rest of
    the code uses.
    """

    def __init__(self, master, width):
        super().__init__(master, state='readonly', width=width, values=[],
                         exportselection=False)

    def delete(self, first, last=None):
        self.configure(values=[])
        self.set('')

    def insert(self, index, value):
        self.configure(values=list(self.cget('values')) + [value])

    def get(self, index):
        return self.cget('values')[index]

    def size(self):
        return len(self.cget('values'))

    def curselection(self):
        index = self.current()
        return (index,) if index >= 0 else ()

    def select_set(self, index):
        self.current(index)


class Caption(tk.Label):
    """A fixed-title label with tooltip showing field info on mouseover."""

    def __init__(self, master, title):
        super().__init__(master, text=title, anchor=tk.E, bg='#bbbdbf',
                         relief=tk.SUNKEN, bd=1, padx=5)
        self.info_text = ''
        self.bind('<Enter>', self._show_tooltip)
        self.bind('<Leave>', self._hide_tooltip)
        self.tooltip = None

    def delete(self, first, last=None):
        """Clear the tooltip info."""
        self.info_text = ''
        if self.tooltip is not None:
            self.tooltip.destroy()
            self.tooltip = None

    def insert(self, index, text):
        """Set the tooltip info to display on mouseover."""
        self.info_text = text

    def _show_tooltip(self, event):
        """Show a tooltip with the field info."""
        if not self.info_text:
            return
        self.tooltip = tk.Toplevel(self)
        self.tooltip.wm_overrideredirect(True)
        x = self.winfo_rootx() + self.winfo_width() // 2
        y = self.winfo_rooty() - 5
        self.tooltip.wm_geometry(f'+{x}+{y}')
        label = tk.Label(self.tooltip, text=self.info_text, bg='lightyellow',
                         fg='black', relief=tk.SOLID, bd=1, padx=4, pady=2)
        label.pack()

    def _hide_tooltip(self, event):
        """Hide the tooltip."""
        if self.tooltip is not None:
            self.tooltip.destroy()
            self.tooltip = None


def make_dropdown(window, x, y, char_width):
    """Make a drop down box at the given position with fixed pixel width."""
    dropdown = Dropdown(window, char_width)
    dropdown.place(x=x, y=y, width=220, height=24)
    return dropdown


def get_var_name_list(cubelist):
    """Return the sorted variable names for the cubes in a file."""
    return sorted(cube.var_name for cube in cubelist
                  if cube.var_name is not None)


def gui(netcdf_file, single_window=True):
    # Load everything
    # Decode times with microsecond precision; this must be set before loading.
    iris.FUTURE.date_microseconds = True
    pv.GPUInfo.start()
    cubelist = iris.load(netcdf_file)

    var_name_list = get_var_name_list(cubelist)

    # Setup a window. The controls are on the left and, in single window
    # mode, the plots are embedded on the right.
    dims = Dimensions()
    window = tk.Tk()
    window.title('Ploterator')
    window.configure(bg='#bbbdbf')
    window.option_add("*font", "lucida 10")

    # Left side: controls and sync buttons
    controls_frame = tk.Frame(window, bg='#bbbdbf')
    controls_frame.pack(side=tk.LEFT, fill=tk.Y)
    controls_frame.pack_propagate(False)
    control_width, control_height = (
        int(value) for value in dims.window_geometry.split('+')[0].split('x'))
    controls_frame.configure(width=control_width, height=control_height)

    # Create a scrollable control panel frame for multiple plots
    scrollbar = tk.Scrollbar(controls_frame, orient=tk.VERTICAL)
    scrollbar.pack(side=tk.RIGHT, fill=tk.Y)

    control_canvas = tk.Canvas(controls_frame, bg='#bbbdbf',
                               highlightthickness=0, height=control_height,
                               yscrollcommand=scrollbar.set)
    control_canvas.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
    scrollbar.configure(command=control_canvas.yview)

    scrollable_frame = tk.Frame(control_canvas, bg='#bbbdbf')
    control_canvas.create_window((0, 0), window=scrollable_frame,
                                 anchor=tk.NW)

    def on_scroll(event=None):
        control_canvas.configure(
            scrollregion=control_canvas.bbox("all"))

    scrollable_frame.bind('<Configure>', on_scroll)

    # Sync buttons at the top
    sync_frame = tk.Frame(scrollable_frame, bg='#bbbdbf')
    sync_frame.pack(fill=tk.X, padx=5, pady=5)

    sync_rotation_var = tk.BooleanVar(value=False)
    sync_zoom_var = tk.BooleanVar(value=False)

    sync_rot_check = tk.Checkbutton(
        sync_frame, text='Sync Rotation', variable=sync_rotation_var,
        bg='#bbbdbf')
    sync_rot_check.pack(side=tk.LEFT, padx=2)

    sync_zoom_check = tk.Checkbutton(
        sync_frame, text='Sync Zoom', variable=sync_zoom_var, bg='#bbbdbf')
    sync_zoom_check.pack(side=tk.LEFT, padx=2)

    # Automatic rotation about the Earth's axes
    spin_frame = tk.Frame(scrollable_frame, bg='#bbbdbf')
    spin_frame.pack(fill=tk.X, padx=5, pady=2)
    tk.Label(spin_frame, text='Spin', bg='#bbbdbf').pack(side=tk.LEFT)
    spin_box = ttk.Combobox(spin_frame, values=list(SPIN_AXES), width=18,
                            state='readonly')
    spin_box.set('Off')
    spin_box.pack(side=tk.LEFT, padx=2)
    tk.Label(spin_frame, text='\u00b0/s', bg='#bbbdbf').pack(side=tk.RIGHT)
    spin_speed = tk.Scale(spin_frame, from_=-60, to=60,
                          orient=tk.HORIZONTAL, length=110, showvalue=True,
                          bg='#bbbdbf', highlightthickness=0)
    spin_speed.set(10)
    spin_speed.pack(side=tk.RIGHT)

    def update_spin(*args):
        manager.set_spin(SPIN_AXES[spin_box.get()], float(spin_speed.get()))

    spin_box.bind('<<ComboboxSelected>>', update_spin)
    spin_speed.configure(command=update_spin)

    # Plot host (right side)
    plot_host = None

    def use_separate_window():
        """Give the whole window to the controls and plot separately."""
        nonlocal plot_host
        if plot_host is not None:
            plot_host.destroy()
            plot_host = None
        window.resizable(False, False)
        window.geometry('{0}x{1}'.format(control_width, control_height))

    if single_window and window.tk.call('tk', 'windowingsystem') == 'x11':
        plot_host = tk.Frame(window, bg='#fdf7ed', width=PLOT_WIDTH,
                             height=PLOT_HEIGHT)
        plot_host.pack(side=tk.RIGHT, fill=tk.BOTH, expand=True)
        window.geometry('{0}x{1}'.format(control_width + PLOT_WIDTH,
                                         PLOT_HEIGHT))
        window.minsize(control_width + 200, 300)
    else:
        use_separate_window()

    # Create the plot manager
    manager = PlotViewManager(plot_host, single_window, use_separate_window,
                              cubelist, var_name_list,
                              Path(netcdf_file))

    # Callback to handle plot closure
    def close_plot(plot_id):
        manager.remove_plot(plot_id)
        window.after_idle(on_scroll)

    # Add first plot
    manager.add_plot()
    control_panel = manager.add_control_panel(scrollable_frame)
    control_panel.on_close = close_plot
    control_panel.frame.pack(fill=tk.X, padx=5, pady=5)
    control_panel.frame.pack_propagate(False)

    # Add button to create more plots
    def add_plot():
        manager.add_plot()
        new_panel = manager.add_control_panel(scrollable_frame)
        new_panel.on_close = close_plot
        new_panel.frame.pack(fill=tk.X, padx=5, pady=5)
        new_panel.frame.pack_propagate(False)
        window.after_idle(on_scroll)

        # Open the new plot
        if plot_host is not None:
            plot_host.after(100,
                            manager.plots[-1].open,
                            f"Plot {len(manager.plots)}")
        else:
            manager.plots[-1].open(f"Plot {len(manager.plots)}")

    add_plot_button = tk.Button(sync_frame, text='+', command=add_plot,
                                width=3)
    add_plot_button.pack(side=tk.LEFT, padx=2)

    # Update sync settings whenever checkboxes change
    def update_sync(*args):
        manager.sync_rotation = sync_rotation_var.get()
        manager.sync_zoom = sync_zoom_var.get()

    sync_rotation_var.trace('w', update_sync)
    sync_zoom_var.trace('w', update_sync)

    # Open plots when window is ready
    def open_when_ready(event=None):
        if event is not None and plot_host is not None:
            plot_host.unbind('<Map>')
        for plot in manager.plots:
            plot.open()

    if plot_host is not None:
        plot_host.bind('<Map>', open_when_ready)
    else:
        window.after_idle(open_when_ready)

    # Keep the plots responsive without blocking the controls
    def pump():
        manager.spin_step()
        for plot in manager.plots:
            plot.pump()
        manager.sync_cameras()
        window.after(PUMP_INTERVAL_MS, pump)

    def on_closing():
        manager.close_all()
        window.destroy()

    window.protocol("WM_DELETE_WINDOW", on_closing)
    pump()
    window.mainloop()
