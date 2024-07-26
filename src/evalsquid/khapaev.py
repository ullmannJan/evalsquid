"""
This module contains helpful functions for khapaev simulations

Methods
-------
def extract_A_eff (data_path, var_param_file='var_param.txt', data_file='Simulations_pb_3.txt'):
    extract the effective area from output_files of khapaev simulations with pb=3

"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Circle
from re import search
from subprocess import Popen
from pathlib import Path
from typing import Union
from itertools import product

from .plotting import plot_env
from .strings import print_name_value_unit, num_2_si_factor, tex_, print_unit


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
    units['A_eff'] = '\micro \meter \squared'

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

def load_H_file(file_path):
    """
    load the data from a file that contains the magnetic field and the inductance
    """
    data = np.genfromtxt(file_path, delimiter=" ", missing_values='*', filling_values=np.nan)
    
    return data.T

def format_H_data(data, position_scale_factor=1e-6, 
                  field_scale_factor=1e3, **kwargs):
    x_unique = np.unique(data[0])
    y_unique = np.unique(data[1])

    # Reshape data[4] to match the grid shape
    data = data.reshape(len(data), len(y_unique), len(x_unique), order='F')
    data[:2] *= position_scale_factor  # Convert to meter
    data[2:] *= field_scale_factor  # Convert to A/m
    return data

def load_setup_file(file_name):
    with open(file_name, "r") as file:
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
            
            
        return ell_command

def extract_structure(ell_list, ax, **kwargs):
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
        # Filter out NaNs and Infs
        vertices_filtered = ~np.isinf(vertices_flat) & ~np.isnan(vertices_flat)
        # Reshape the filtered vertices into (-1, 2). This assumes that the filtered list length is even.
        vertices = []
        for i in range(len(vertices_filtered)):
            vertices.append(line_starts[i])
            if vertices_filtered[i]:
                vertices.append(line_mids[i])
                
        polygons.append(vertices)                
    
    holes = ell_list[ell_list[:,1]==3][:,2:5]
    
    for hole in holes:
        ax.add_patch(Circle(hole[:2], hole[2], edgecolor='black', facecolor='none', alpha=0.5))
    for polygon in polygons:
        ax.add_patch(Polygon(polygon, closed=True, edgecolor='black', facecolor='none', alpha=0.5))
    
    
def plot_H_field(x, y, z, ax=None, units=(1e-6,1e-6,1), 
                 show=False, close=True, tight_layout=False, save_loc=None,
                 transform_axis=(0, 0, 1, 1),
                 **kwargs):

    if ax is None:
        fig, ax = plt.subplots()
    
    # Plot heatmap
    c = ax.pcolormesh(x/units[0], 
                      y/units[1], 
                      z/units[2], 
                      shading='auto',**kwargs)
    cbar = plt.colorbar(c, ax=ax)  # To show the color scale
    
    ax.set_xlabel(print_name_value_unit("x", unit=num_2_si_factor(units[0])+r'\meter'))
    ax.set_ylabel(print_name_value_unit("y", unit=num_2_si_factor(units[1])+r'\meter'))
    cbar.set_label(print_name_value_unit("H", unit=num_2_si_factor(units[2])+r'\ampere \per \meter'))
    
    plot_env(show=show, 
        close=close, 
        tight_layout=tight_layout, 
        save_loc=save_loc, 
        ax=ax, 
        transform_axis=transform_axis)
    return ax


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
                    label=label, **plot_params)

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

def read_out_file(fname: Union[str, Path]) -> dict:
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