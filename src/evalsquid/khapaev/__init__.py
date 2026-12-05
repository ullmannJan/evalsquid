"""
This module contains helpful functions for khapaev simulations
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Circle, Ellipse
from matplotlib.path import Path as PlotPath
from matplotlib.patches import PathPatch
from re import search
from pathlib import Path
from typing import Union
from itertools import product
import glob
from datetime import datetime
import re
from shapely.geometry import Polygon as SPolygon, Point, LinearRing
from shapely.ops import unary_union
from shapely import affinity

from evalsquid.plotting import plot_env
from evalsquid.strings import print_name_value_unit, num_2_si_factor, tex_, print_unit


def extract_A_eff (data_path, var_param_file='var_param.txt', data_file='Simulations_pb_3.txt'):
    """
    extract the effective area from output_files of khapaev simulations with pb=3
    in form of a data_frame and its units
    
    Parameters
    ----------
    data_path: pathlib.Path / str
        path to the root folder where simulations have been done and stored
    var_param_file: str
        file_name of file that contains the changed_param and its values
    data_file: str
        file_name of file that contains all output files of simulations
    """
    #load data  
    with open(data_path/var_param_file) as file:
        var_param_name = file.readline().removesuffix('\n')
        var_param_data = np.loadtxt(file)

    with open(data_path/data_file) as file:
        data_files = file.read().splitlines()

    #organize data in pd.dataframe
    data = {
        var_param_name: var_param_data,
        'bn': np.empty(var_param_data.size),
        'no_of_fluxoids': np.empty(var_param_data.size),
    }
    units = {
        'bn': r'\milli \ampere \per \micro \meter',
        'no_of_fluxoids': r'\micro \meter \milli \ampere'
    }
    df = pd.DataFrame(data)


    for i, d_file in enumerate(data_files):

        name = d_file.removesuffix('.upm.mlw.log')
        df['bn'][i] = float(search(r'bn = ([-+]?\d+)', open(data_path/f'{name}.txt').read()).group(1))
        df['no_of_fluxoids'][i] = float(search(r'Fluxoids in holes: *([-+]?\d+\.?\d*)', open(data_path/d_file).read()).group(1))

    df['A_eff'] = df.no_of_fluxoids / df.bn
    units['A_eff'] = r'\micro \meter \squared'

    return df, units

def extract_inductance (data_path, var_param_file='var_param.txt', data_file='Simulations_pb_0.txt'):
    """
    extract the inductance from output_files of khapaev simulations with pb=3
    in form of a data_frame and its units
    
    Parameters
    ----------
    data_path: pathlib.Path / str
        path to the root folder where simulations have been done and stored
    var_param_file: str
        file_name of file that contains the changed_param and its values
    data_file: str
        file_name of file that contains all output files of simulations
    """
    #load data  
    with open(data_path/var_param_file) as file:
        var_param_name = file.readline().removesuffix('\n')
        var_param_data = np.loadtxt(file)

    with open(data_path/data_file) as file:
        data_files = file.read().splitlines()

    #organize data in pd.dataframe
    data = {
        var_param_name: var_param_data,
        'inductance': np.empty(var_param_data.size),
    }
    units = {
        'inductance': r'\pico \henry'
    }
    df = pd.DataFrame(data)


    for i, d_file in enumerate(data_files):
        
        load_data = np.genfromtxt(data_path/d_file, skip_header=6, skip_footer=1)
        L = load_data[2:]
        df['inductance'][i] = L

    return df, units

def load_H_file(file_path, 
                delimiter=" ", 
                missing_values='*', 
                filling_values=np.nan, 
                usecols = range(6),
                **kwargs):
    """
    load the data from a file that contains the magnetic field and the inductance
    """
    data = np.genfromtxt(file_path, 
                         delimiter=delimiter, 
                         missing_values=missing_values, 
                         filling_values=filling_values,
                         usecols=usecols,
                         **kwargs)
    
    return data.T

def format_H_data(data, 
                  position_scale_factor:float = 1e-6, 
                  field_scale_factor:float = 1e3, 
                  spatial_sep:int = 2,
                  **kwargs) -> np.ndarray:
    """Format the data from the H file and reshape it to the correct shape.
    Default scaling for SI units

    Args:
        data (np.ndarray): The data from load_H_file
        position_scale_factor (float, optional): Scaling for positions. Defaults to 1e-6.
        field_scale_factor (float, optional): scaling for magnetic fields. Defaults to 1e3.
        spatial_sep (int, optional): which columns are spatial and which are magnetic. 
            This is important because .hpl-files have xy but .hpt-files have xyz coords. Defaults to 2.

    Returns:
        np.ndarray: reshaped data in len(data)xNxM shape
    """
    x_unique = np.unique(data[0])
    y_unique = np.unique(data[1])

    # Reshape data[4] to match the grid shape
    data = data.reshape(len(data), len(y_unique), len(x_unique), order='F', **kwargs)
    data[:spatial_sep] *= position_scale_factor  # Convert to meter
    data[spatial_sep:] *= field_scale_factor  # Convert to A/m
    return data

def load_setup_file(file_name:str|Path) -> dict:
    """loads khapaev setup file and returns the data as dictionary

    Args:
        file_name (str|Path): path to setup file

    Returns:
        dict: dictionary with the data from the setup file
    """
    with open(file_name, "r") as file:
<<<<<<< HEAD
        lines = file.readlines() 
=======
        lines = file.readlines()
        # get all lines that start will ell
        ell_lines = [line.strip("\n").strip() for line in lines if line.strip().startswith('ell')]
        # detect if split up by tab or space
        if "\t" in ell_lines[0]:
            ell_lines_split = [line.split("\t") for line in ell_lines]
        else:
            ell_lines_split = [line.split(" ") for line in ell_lines]
            
        ell_command = np.full((len(ell_lines), 8), np.nan)
        for i, line in enumerate(ell_lines_split):
            # remove first element of line (ell)
            for j, val in enumerate(line[1:]):
                # in case some of the values use different delimiters
                if " " in val:
                    for k, v in enumerate(val.split(" ")):
                        try:
                            ell_command[i, j+k] = float(v)
                        except ValueError:
                            ell_command[i, j+k] = np.inf
                    break
                try:
                    ell_command[i, j] = float(val)
                except ValueError:
                    ell_command[i, j] = np.inf
                    
        output = dict(ell=ell_command)
            
        cond_lines = [re.split(r'\s+', line.strip())[1:] for line in lines if line.strip().startswith('cond')]
        if cond_lines:
            output["cond"] = np.array(cond_lines).astype(float)
        
        hc_lines = [re.split(r'\s+', line.strip())[1:] for line in lines if line.strip().startswith('hc')]
        if hc_lines:
            output["hc"] = np.array(hc_lines).astype(float)
            
        # get line that contains ah
        keywords = ["ah", "ahb", "bn", "lmbd", "grds", "avg", "ms", "tol"]
        def read_keyword(keyword):
            poss = [line.split("=")[-1].strip() for line in lines if line.strip().startswith(keyword)]
            if poss:
                # only turn to float if possible
                if poss[-1].replace(".", "").isdigit():
                    return float(poss[-1])
                return poss[-1]
            return None
        
        for keyword in keywords:
            output[keyword] = read_keyword(keyword)
            
        # add the file content as string
        output["file_content"] = lines
>>>>>>> 974f0842aad641ba5310071848047cb82bea789f

        return load_setup(lines)


def load_setup(lines:list[str]) -> dict:
    """loads khapaev setup file and returns the data as dictionary

    Args:
        file_name (str|Path): path to setup file

    Returns:
        dict: dictionary with the data from the setup file
    """

    # get all lines that start will ell
    ell_lines = [line.strip("\n").strip() for line in lines if line.strip().startswith('ell')]
    # detect if split up by tab or space
    if "\t" in ell_lines[0]:
        ell_lines_split = [line.split("\t") for line in ell_lines]
    else:
        ell_lines_split = [line.split(" ") for line in ell_lines]
        
    ell_command = np.full((len(ell_lines), 8), np.nan)
    for i, line in enumerate(ell_lines_split):
        # remove first element of line (ell)
        for j, val in enumerate(line[1:]):
            # in case some of the values use different delimiters
            if " " in val:
                for k, v in enumerate(val.split(" ")):
                    try:
                        ell_command[i, j+k] = float(v)
                    except ValueError:
                        ell_command[i, j+k] = np.inf
                break
            try:
                ell_command[i, j] = float(val)
            except ValueError:
                ell_command[i, j] = np.inf
                
    output = dict(ell=ell_command)
        
    cond_lines = [re.split(r'\s+', line.strip())[1:] for line in lines if line.strip().startswith('cond')]
    if cond_lines:
        output["cond"] = np.array(cond_lines).astype(float)
    
    hc_lines = [re.split(r'\s+', line.strip())[1:] for line in lines if line.strip().startswith('hc')]
    if hc_lines:
        output["hc"] = np.array(hc_lines).astype(float)
        
    # get line that contains ah
    keywords = ["ah", "ahb", "bn", "lmbd", "grds", "avg", "ms", "tol"]
    def read_keyword(keyword):
        poss = [line.split("=")[-1].strip() for line in lines if line.strip().startswith(keyword)]
        if poss:
            # only turn to float if possible
            if poss[-1].replace(".", "").isdigit():
                return float(poss[-1])
            return poss[-1]
        return None
    
    for keyword in keywords:
        output[keyword] = read_keyword(keyword)
        
    # add the file content as string
    output["file_content"] = lines

    return output

def extract_structure(ell_list, **kwargs):
    structures = np.unique(ell_list[:,0])
    
    polygons = []
    for structure_idx in structures:
        # find all lines that belong to the structure
        idxs = np.where(ell_list[:,0]==structure_idx)[0]

        # get only structure without holes
        structure = ell_list[idxs]
        structure = structure[structure[:,1] != 3]
        line_starts = structure[:,2:4]
        line_mids = structure[:,4:6]
        line_ends = structure[:,6:8]
        # get the column of letters
        vertices_flat = line_ends[:,0]
        # Filter out NaNs and Infs, thereby detecting arcs
        vertices_filtered = ~np.isinf(vertices_flat) & ~np.isnan(vertices_flat)
        # Reshape the filtered vertices into (-1, 2). This assumes that the filtered list length is even.
        vertices = []
        for i in range(len(vertices_filtered)):
            vertices.append(line_starts[i])
            if vertices_filtered[i]:
                # arc
                mid = line_starts[i] + 0.5*(line_ends[i]-line_starts[i])
                mid2front = line_mids[i]-mid
                n=4
                for j in range(-n+1,n):
                    angle = -np.pi/2/n*j
                    rotmat = np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])
                    rotated = rotmat@mid2front
                    vertices.append(mid + rotated)
                # vertices.append(line_mids[i])
                
        polygons.append(vertices)                
    
    holes = ell_list[ell_list[:,1]==3][:,2:5]
    
    return polygons, holes


def plot_structures(polygons, holes, ax=None, unit:float=1, shift=(0, 0),
                    facecolor_hole='none',
                    angle=0,
                    mirror_x=False,
                    mirror_y=False,
                    alpha_hole=1,
                    union_resolution: int = 64,
                    draw_hole_edges: bool = False,
                    hole_edgecolor=None,
                    hole_linewidth=None,
                    hole_linestyle='-',
                    **kwargs):
    """Plot merged structures with holes subtracted using shapely only."""
    if ax is None:
        _, ax = plt.subplots()

    shift = np.array(shift, dtype=float)
    cos_ang = np.cos(np.deg2rad(angle))

    # Build shapely polygons
    s_polys = []
    for poly in polygons:
        arr = np.array(poly, dtype=float)/unit - shift
        arr[:,1] *= cos_ang
        if mirror_x:
            arr[:,0] *= -1
        if mirror_y:
            arr[:,1] *= -1
        if len(arr) >= 3:
            sp = SPolygon(arr)
            if sp.is_valid and not sp.is_empty:
                s_polys.append(sp)
    if not s_polys:
        return ax

    merged = unary_union(s_polys)

    # Subtract holes
    if holes is not None and len(holes):
        for cx, cy, r, *extra in holes:
            cx, cy = np.array([cx, cy])/unit - shift
            cy *= cos_ang
            if mirror_x:
                cx *= -1
            if mirror_y:
                cy *= -1
            rx = r/unit
            ry = r/unit * cos_ang
            base = Point(cx, cy).buffer(1.0, resolution=union_resolution)
            ellipse = affinity.scale(base, rx, ry)
            merged = merged.difference(ellipse)

    def polygon_to_oriented_path(spoly: SPolygon):
        verts = []
        codes = []
        # Ensure exterior CCW and interiors opposite (Matplotlib uses nonzero fill rule)
        exterior_coords = list(spoly.exterior.coords)
        exterior_ring = LinearRing(exterior_coords)
        exterior_ccw = exterior_ring.is_ccw

        def add_ring(ring_coords, is_hole=False):
            ring_list = list(ring_coords)
            if ring_list[0] != ring_list[-1]:
                ring_list.append(ring_list[0])
            ring_ring = LinearRing(ring_list)
            ring_ccw = ring_ring.is_ccw
            # For nonzero fill rule holes must have opposite orientation to exterior
            if is_hole and (ring_ccw == exterior_ccw):
                ring_list.reverse()
            verts.extend(ring_list)
            codes.extend([PlotPath.MOVETO] + [PlotPath.LINETO]*(len(ring_list)-2) + [PlotPath.CLOSEPOLY])

        add_ring(exterior_coords, is_hole=False)
        for interior in spoly.interiors:
            add_ring(interior.coords, is_hole=True)

        return PlotPath(np.asarray(verts), codes)

    def draw_geom(g):
        if g.geom_type == "Polygon":
            path = polygon_to_oriented_path(g)
            patch = PathPatch(
                path,
                facecolor=kwargs.get('facecolor', 'none'),
                edgecolor=kwargs.get('edgecolor', 'k'),
                linewidth=kwargs.get('linewidth', 1),
                linestyle=kwargs.get('linestyle', '-'),
                antialiased=True,
                alpha=kwargs.get('alpha', 1)
            )
            ax.add_patch(patch)

            if draw_hole_edges and len(g.interiors):
                hec = hole_edgecolor if hole_edgecolor is not None else kwargs.get('edgecolor', 'k')
                hlw = hole_linewidth if hole_linewidth is not None else kwargs.get('linewidth', 1)
                for interior in g.interiors:
                    ring = list(interior.coords)
                    if ring[0] != ring[-1]:
                        ring.append(ring[0])
                    ring = np.array(ring)
                    hole_path = PlotPath(ring, [PlotPath.MOVETO] + [PlotPath.LINETO]*(len(ring)-2) + [PlotPath.CLOSEPOLY])
                    ax.add_patch(PathPatch(
                        hole_path,
                        facecolor=facecolor_hole,
                        edgecolor=hec,
                        linewidth=hlw,
                        linestyle=hole_linestyle,
                        alpha=alpha_hole,
                        fill=False
                    ))
        elif g.geom_type == "MultiPolygon":
            for part in g.geoms:
                draw_geom(part)

    draw_geom(merged)
    return ax


def plot_H_field(x, y, z, ax=None, units=(1e-6,1e-6,1), 
                 show=False, close=True, tight_layout=False, save_loc=None,
                 transform_axis=(0, 0, 1, 1),
                 xlabel=("x", r"\meter"),
                 ylabel=("y", r"\meter"),
                 zlabel=("H", r"\ampere \per \meter"),
                 cbar=True,
                 contour=False,
                 levels=20,
                 colorbar_loc='right',
                 **kwargs):
    """plot the magnetic field from khapaev simulations

    Args:
        x (np.ndarray): x-coordinates
        y (np.ndarray): y-coordinates
        z (np.ndarray): z-values
        ax (_type_, optional): plt.Axis. Defaults to None.
        units (tuple, optional): scaling factors of the axis. Defaults to (1e-6,1e-6,1).
        show (bool, optional): plot_env variable. Defaults to False.
        close (bool, optional): plot_env variable. Defaults to True.
        tight_layout (bool, optional): plot_env variable. Defaults to False.
        save_loc (_type_, optional): plot_env variable. Defaults to None.
        transform_axis (tuple, optional): _desplot_env variablecription_. Defaults to (0, 0, 1, 1).
        xlabel (tuple, optional): x labels. Defaults to ("x", r"\meter").
        ylabel (tuple, optional): y labels. Defaults to ("y", r"\meter").
        zlabel (tuple, optional): z labels. Defaults to ("H", r"\ampere \per \meter").
        cbar (bool, optional): whether to plot the colorbar. Defaults to True.
        contour (bool, optional): whether to use plt.pcolormesh or plt.contourf. Defaults to False.
        levels (int, optional): levels of contour plot. Only usable with contour=True. Defaults to 20.
        colorbar_loc (str, optional): _description_. Defaults to 'right'.

    Returns:
        tuple: plt.Axis, plt.Colorbar
    """

    if ax is None:
        _, ax = plt.subplots()
        
    
    # Plot heatmap
    if contour:
        c = ax.contourf(x/units[0], 
                        y/units[1], 
                        z/units[2], 
                        levels=levels,
                        shading='auto',
                        **kwargs)
    else:
        c = ax.pcolormesh(x/units[0], 
                        y/units[1], 
                        z/units[2], 
                        shading='auto',
                        **kwargs)
    
    if cbar:
        cbar = plt.colorbar(c, ax=ax, location=colorbar_loc)  # To show the color scale
        plot_env(ax=cbar.ax,
                 transform_axis=transform_axis,
                 close=False)
                 
    
    if xlabel is not None:
        ax.set_xlabel(print_name_value_unit(xlabel[0], unit=num_2_si_factor(units[0])+xlabel[1]))
    if ylabel is not None:
        ax.set_ylabel(print_name_value_unit(ylabel[0], unit=num_2_si_factor(units[1])+ylabel[1]))
    if zlabel is not None and cbar:
        if isinstance(zlabel, tuple):
            cbar.set_label(print_name_value_unit(zlabel[0], unit=num_2_si_factor(units[2])+zlabel[1]))
        else:
            cbar.set_label(zlabel)
    
    
    plot_env(show=show, 
        close=close, 
        tight_layout=tight_layout, 
        save_loc=save_loc, 
        ax=ax, 
        transform_axis=transform_axis)
    return ax, cbar


def plot_slice_x(slice_values, x, y, z, 
                 x_factor=1,
                 y_factor=1,
                 z_factor=1, 
                 x_offset=.0,
                 units = (1,1,1),
                 ax=None,
                 show=False, 
                 close=True, 
                 tight_layout=False, 
                 save_loc=None,
                 transform_axis=(-0.025,0, 0.9, 0.95),
                 **plot_params):
    
    if ax is None:
        _, ax = plt.subplots()
    
    # find correct files for given I_terms
    if isinstance(slice_values, (list, np.ndarray)):
        
        for y_value in slice_values:
            index = int(np.round(np.mean(np.argmin(np.abs(y - y_value), axis=1)))) 
           
            ax.plot((x[:,index]+x_offset)*x_factor/units[0], 
                    z[:,index]*z_factor/units[2], 
                    **plot_params)

        if y_factor != 1:
            leg = ax.legend(title=r"$i_{\text{term}}$ ", 
                            loc='center left', 
                            bbox_to_anchor=(1, 0.5), 
                            fancybox=False)
        else:
            leg = ax.legend(title=print_name_value_unit("I","term", unit=num_2_si_factor(units[1])+r"\ampere"), 
                            loc='center left', 
                            bbox_to_anchor=(1, 0.5), 
                            fancybox=False)

        for label in leg.texts:
            text = label.get_text()
            if not "{-" in text:
                text = "+"+text
            label.set_text(tex_(text))
            label.set_position((0,3))

    
    elif slice_values is None:
        ax.plot((x+x_offset)*x_factor/units[0], 
                z*z_factor/units[2], 
                **plot_params)
        
        
    else:
        index = int(np.round(np.mean(np.argmin(np.abs(y - slice_values), axis=0)))) 
        ax.plot((x[index]+x_offset)*x_factor/units[0], 
                z[index]*z_factor/units[2], **plot_params)
        
    ax.set_xlabel(print_name_value_unit("x", unit=num_2_si_factor(units[0])+r'\meter'))


    ax.grid(which='major', alpha=0.5)
    ax.grid(which='minor', alpha=0.1)
    plot_env(show=show, 
            close=close, 
            tight_layout=tight_layout, 
            save_loc=save_loc, 
            ax=ax, 
            transform_axis=transform_axis)

    return ax

def create_hpl_file(file_name:Union[str, Path], x_ranges:list[tuple], y_ranges:list[tuple], heights:list[float], steps:list[Union[tuple, int]]):
    """Create a hpl file with all combinations of x_ranges, y_ranges, height, steps

    Args:
        file_name (Union[str, Path]): file_path to save the hpl file
        x_ranges (list[tuple]): x_ranges to be used in the hpl file
        y_ranges (list[tuple]): y_ranges to be used in the hpl file
        heights (list[float]): height to be used in the hpl file
        steps (list[Union[tuple, int]]): steps as tuple (or int for symmetric) to be used in the hpl file
    """
    
    file_name = Path(file_name)
    # if file_name.suffix != ".Hpl":
    #     raise ValueError(f"file_name must end with '.Hpl'. File_name: {file_name.name}")
    
    with open(file_name, "w") as file:
        # go through all combinations of x_ranges, y_ranges, height, steps
        for combination in product(x_ranges, y_ranges, heights, steps):
            x_range, y_range, height, steps = combination
            
            # check if steps is a tuple or an int
            if isinstance(steps, int):
                steps_x = steps
                steps_y = steps
            else:
                steps_x, steps_y = steps
        
            line = f"{x_range[0]} {x_range[1]} {y_range[0]} {y_range[1]} {height} {steps_x} {steps_y}\n"
            file.write(line)
            
def create_hpt_file(file_name:Union[str, Path], 
                    start_point:np.ndarray, 
                    g_vector:np.ndarray, 
                    h_vector:np.ndarray, 
                    g_steps:tuple,
                    h_steps:tuple):
    """Returns hpl file with point in plane A: x = start_point + g_vector * x + h_vector * y

    Args:
        file_name (Union[str, Path]): file_name to save the hpt file
        start_point (np.ndarray): origin of plane A
        g_vector (np.ndarray): vector in one direction
        h_vector (np.ndarray): vector in second direction
        g_steps (tuple): _description_
        h_steps (tuple): _description_
    """
    x_steps = np.linspace(*g_steps, endpoint=True)
    y_steps = np.linspace(*h_steps, endpoint=True)
    
    points = start_point + np.outer(x_steps, g_vector)[:, None, :] + np.outer(y_steps, h_vector)[None, :, :]
    points = points.reshape(-1, 3)
    
    np.savetxt(file_name, points, delimiter=' ', fmt="%f")
    
    return points
    

def read_out_file(fname: Union[str, Path]) -> dict:
    """Returns important data of out-file in a dictionary

    Args:
        fname (Union[str, Path]): file_path to the out-file

    Returns:
        dict: Dictionary containing the inductance and other important data
    """
    with open(fname, 'r') as file:
        if file.readline().strip():
            # pb 2 or 3 have content in first line
            return read_out_pb23(fname)
        else:
            # pb 0 or 1 have no content in first line
            return read_out_pb01(fname) 

def read_out_pb01(fname: Union[str, Path]) -> dict:
    
    L = []
    with open(fname) as istream:
        # The first line contains nothing
        istream.readline()
        
        for line in istream:
            if "Inductance matrix" in line:
                # skip one more line
                istream.readline()
                
                for l in istream:
                    values = [s.strip() for s in l.strip().split(" ") if s]
                    if values:
                        L.append([float(v.strip()) for v in values])
                    else:
                        break
                break
            
    return dict(L=L, pb=0)


def read_out_pb23(fname: Union[str, Path]) -> tuple:
    data = dict(L=read_inductance_pb23(fname))
    
    with open(fname, 'r') as file:
        lines = file.readlines()
    
    i = 0
    while i < len(lines):
        line = lines[i].strip()
        if line.startswith("input file:"):
            data["input file"] = line.split(": ")[1]
        elif line.startswith("pb:"):
            data["pb"] = int(line.split(": ")[1])
        elif line.endswith("holes"):
            data["holes"] = int(line.split(" ")[0])
        elif line.endswith("terminal currents"):
            data["terminal currents"] = int(line.split(" ")[0])
        elif line.startswith("Fluxoids in holes"):
            i += 1  # Skip to the values
            fluxoids = np.empty(data['holes'])
            for k in range(data['holes']):
                fluxoids[k] = float(lines[i+k].strip())
            i += data['holes']    
            data["fluxoids"] = fluxoids
            continue  # Skip the increment since we're already moving to the next line
        elif line.startswith("Self H current energy"):
            i += 1
            data["self H current energy"] = float(lines[i].strip())
            return data 
        
        i += 1
          
    return data
    

def read_inductance_pb23(fname: Union[str, Path]) -> list[list[float]]:
    """Read the inductance matrix of a finished simulation in circuit form.

    Arguments:
        fname: The simulation's `.out` file.

    Returns:
        The inductance matrix.

    """
    L_values = {}
    with open(fname) as istream:
        # The first line contains the input file name.
        istream.readline()
        rows, cols = 0, 0
        # get size of the inducatance matrix
        for line in istream:
            if "full inductance matrix" in line:
                rows = int(line[0])
                cols = int(line[4])
                break
        # read the inductance matrix    
        values = []
        for line in istream.readlines()[:(rows*(cols+1))//2]:
            # The line has the format ' +i +j +L .*\n'.
            values = [x for x in line[:-1].strip().split(' ') if x]
            values[0] = int(values[0])
            values[1] = int(values[1])
            values[2] = float(values[2])
            L_values[(values[0], values[1])] = values[2]
            L_values[(values[1], values[0])] = values[2]
    # We rely on the values being sorted; values[0] should be the maximum index.
    return [[L_values[(i+1, j+1)] for j in range(rows)] for i in range(cols)]


def combine_coords(file_path, search_string: str = "*.txt", **kwargs):
    
    data = []
    for file in glob.glob(str(file_path/search_string)):
        print(file)
        data.append(np.loadtxt(file, **kwargs))
    return np.row_stack(data)

def create_polyb_command(coords, nc=0, terminals=None):
    """Create polyb command from coords

    Args:
        coords (np.ndarray): coordinates of points
        nc (int, optional): number of conductors. Defaults to 0.
        terminals (list, optional): terminals of conductors. Defaults to [None].

    Returns:
        list: polyb command
    """
    raise NotImplementedError("Not implemented yet")
    polyb = ["polyb", nc]
    if terminals is not None:
        raise NotImplementedError("Terminals not implemented yet")
    
    polyb.extend(coords.flatten())
    print(len(polyb))
    return [polyb]

def create_ell_hole(conductor_number, center, radius, hole_id, **kwargs):
    ell = create_ell_circle(conductor_number, center, radius, **kwargs)[0]
    ell.append("h")
    ell.append(hole_id)
    return [ell]

def create_ell_circle(conductor_number, center, radius, clockwise=False):
    if clockwise:
        orientation = -1
    else:
        orientation = 1
    return [["ell", conductor_number, 3, center[0], center[1], radius, orientation]]

def create_ell_command(coords, k:int = 0, forms:int|list[int] = 0, line_types: str = "", ids=None) -> list[list]:
    """Create ell commands from coords

    Args:
        coords (np.ndarray): coordinates of points
        k (int, optional): index of conductor: Defaults to 0.
        form (int, optional): form of conductor part (e.g. Straight, Arc, Circle, etc.). Defaults to 0.
        line_type (str, optional): Type of Line. Defaults to "".

    Returns:
        list: list of ell commands
    """
    khapaev = []
    if isinstance(forms, int):
        forms = np.full(len(coords), forms)
    # check if ids is integer
    if isinstance(ids, int):
        ids = np.full(len(forms), ids)
    if isinstance(line_types, str):
        line_types = [line_types]*len(coords)
    coords = [*coords, coords[0]]

    for i, form in enumerate(forms):
        match form:
            case 0:
                # g1, g2 = coords[i]
                line = ["ell", k, form, *coords[i], *coords[i+1][:2]]
            case 1:
                # g1, g2, g3, g4, g5 = coords[i]
                line = ["ell", k, form, *coords[i]]
            case 2:
                # g1, g2, g3, g4 = coords[i]
                line = ["ell", k, form, *coords[i], *coords[i+1][:2]]
            case 3:
                # g1, g2, g3, g4 = coords[i]
                line = ["ell", k, form, *coords[i]]
        
        if line_types[i] == "h" or line_types[i] == "t":
            line.append(line_types[i])
            line.append(ids[i]) 
        
        khapaev.append(line)       
    
    return khapaev

def save_ell_commands(file_path, ell_commands):
    with open(file_path, "w") as file:
        for line in ell_commands:
            file.write("\t".join(map(str, line)) + "\n")
            
def combine_ells(*ells_list):
    """Combine ell commands and return as list
    """
    output = []
    for ells in ells_list:
        for ell in ells:
            output.append(ell)
    return output

def create_config_file(file_path:str|Path,
                        cond:list[list],
                        pointinpatch:list[list],
                        pointinhole:list[list],
                        ells:list[list],
                        pb = 0, nc = 1,
                        ah = .005, ahb = 0.005,
                        tol = 2e-7,
                        lmbd = .1, bn = 0 , grds = 1,
                        avg = "on",
                        ms:dict[list[float]] = None,
                        patch:list[list]=[],
                        hc:list[list[int]]=[],
                        usetriangle = True,):
    """Create a config file for khapaev simulations

    Args:
        file_path (str|Path): file_path to save the config file
        cond (list[list]): thickness of layers (cond command)
        pointinpatch (list[list]): points in patch (pointinpatch command)
        pointinhole (list[list]): points in hole (pointinhole command)
        ells (list[list]): ell coords
        pb (int, optional): problem type. Defaults to 0.
        nc (int, optional): number of conductor. Defaults to 1.
        ah (float, optional): grid size. Defaults to .005.
        ahb (float, optional): grid size of magnetic field. Defaults to 0.005.
        tol (_type_, optional): numerical tolerance. Defaults to 2e-7.
        lmbd (float, optional): london penetration depth. Defaults to .1.
        bn (int, optional): external magnetic field (depends on problem type). Defaults to 0.
        grds (int, optional): unit conversion factor. Defaults to 1.
        avg (str, optional): whether to average over layers. Defaults to "on".
        ms (_type_, optional): Dictionary with the conductors as keys and lists of layer heights as elements. Defaults to None.
        hc (list[list[int]], optional): _description_. Defaults to [].
        usetriangle (bool, optional): efficient triangle calculation for mesh. Defaults to True.
    """
    Path(file_path).parent.mkdir(parents=True, exist_ok=True)

    with open(file_path, "w") as file:
        lines = [f"REM {datetime.now()}\n"]
        lines.append(f"nc = {nc}")
        lines.append(f"pb = {pb}")
        lines.append(f"ah = {ah}")
        lines.append(f"ahb = {ahb}")
        lines.append(f"tol = {tol}")
        lines.append(f"lmbd = {lmbd}")
        lines.append(f"bn = {bn}")
        lines.append(f"grds = {grds}")
        lines.append(f"avg = {avg}")
        if usetriangle:
            lines.append("usetriangle")
        for pointinp in pointinpatch:
            string = '\t'.join((map(str, pointinp)))
            lines.append(f"pointinpatch\t{string}")
        for pointinh in pointinhole:
            string = '\t'.join((map(str, pointinh)))
            lines.append(f"pointinhole\t{string}")
        for con in cond:
            string = '\t'.join((map(str, con)))
            lines.append(f"cond\t{string}")
        for pat in patch:
            string = '\t'.join((map(str, pat)))
            lines.append(f"patch\t{string}")
        for h in hc:
            string = '\t'.join((map(str, h)))
            lines.append(f"hc\t{string}")
        if ms is not None:
            if avg == "on":
<<<<<<< HEAD
                print("avg = on, not compatible with ms command")
=======
                raise "avg = on, not compatible with ms command"
>>>>>>> 974f0842aad641ba5310071848047cb82bea789f
            for key, values in ms.items():
                lines.append(f"ms\t{key}\t{values}")
        lines.append("\n")
        for line in ells:
            lines.append("\t".join(map(str, line)))

        file.writelines(line + "\n" if line != "\n" else line for line in lines)
