import numpy as np
from pathlib import Path
from typing import Union
import glob
from datetime import datetime
import yaml

from evalsquid.khapaev import load_H_file, format_H_data, create_hpt_file
from evalsquid .constants import MU_0


def amplitude_modulation(array:np.ndarray, minimum_index:int, shift:bool=False) -> float:
    """Get the amplitude modulation of an array at a certain index

    Args:
        array (np.ndarray): array to get the amplitude modulation of
        minimum_index (int): index of modulation point
        shift (bool, optional): whether to shift data up to only have positive numbers. Defaults to False.

    Returns:
        float: amplitude modulation value
    """
    
    if shift:
        array_shift = array + np.abs(np.min(array))
    else:
        array_shift = array
        
    return (np.max(array_shift)-array_shift[minimum_index]) / (np.max(array_shift)+array_shift[minimum_index])
    

def extract_spatial_resolutions(dirs:str, magnetic_field_files:str, 
                                output_path:Union[str, Path],
                                criterion:float=0.153, 
                                ): 
     
    names = glob.glob(str(dirs))
    # load .Hpl or other files that were the inputs for the magnetic field calculations
    star_index = magnetic_field_files.find("*")
    calcH_data = np.loadtxt(Path(names[0]) / magnetic_field_files[:star_index-1])
    heights = calcH_data[:, 4]

    spatial_resos = np.empty((len(names), len(heights)))
    diameters = np.empty(len(names))
    # iterate over all directories
    for q, name in enumerate(names):
        files = glob.glob(str(Path(name) / magnetic_field_files))
            
        diameters[q] = float(Path(name).name[29:])
        for k in range(len(files)):
            file = Path(files[0]).parent / magnetic_field_files.replace("*", f"{k+1}")
            print(file)
            data = load_H_file(file)
            data = format_H_data(data, field_scale_factor=-1e3,
                            position_scale_factor=-1e-6)
            
            output = np.empty((2, data.shape[2]//2))
            distances = np.empty(data.shape[2]//2)
            
            for index in range(data.shape[2]//2):
                i = index - data.shape[2]//4
                j = 0
            
                interval_x = slice(data.shape[2]//4-i//2, -data.shape[2]//4-i//2)
                interval_y = slice(data.shape[1]//4-j//2, -data.shape[1]//4-j//2)
                
                x_fixed = data[0, interval_y, interval_x]
                # y_fixed = data[1, interval_y, interval_x]
                fixed = data[4, interval_y, interval_x]
                
                interval_x = slice(interval_x.start+i, interval_x.stop+i)
                interval_y = slice(interval_y.start+j, interval_y.stop+j)
                
                x_mov = data[0, interval_y, interval_x]
                # y_mov = data[1, interval_y, interval_x]
                moving = data[4, interval_y, interval_x]   
                summed = fixed+moving
                integrated = np.sum(summed, axis=0)
                
                distances[index] = x_fixed[0,0] - x_mov[0,0]
                output[0, index] = integrated[integrated.shape[0]//2]
                output[1, index] = amplitude_modulation(integrated, integrated.shape[0]//2, shift=False)
            
            # get non distinguishable points
            not_dist_idxs = np.where(output[1] <= criterion)[0]
            if len(not_dist_idxs) == 0:
                # plot if something is wrong
                # plt.plot(distances, output[0]/output[0].max(), label=f"{heights[k]} nm")
                # plt.plot(distances, output[1], label=f"{heights[k]} nm")   
                # plt.pcolormesh(data[0], data[1], data[4])
                # plt.show()
                spatial_resos[q, k] = np.nan
            else:
                spatial_resos[q, k] = np.diff(distances[not_dist_idxs[[0,-1]]])
                
        # plt.plot(heights, spatial_resos[q]*1e9, 'x-', label=diameters[q]*1e3)
    
    np.savetxt(output_path, 
               np.column_stack((heights, spatial_resos.T)),
               header = "heights[um]/spatial_resolutions[m] " + " ".join(map(str, diameters)))
    
    return heights, spatial_resos, diameters

def load_spatial_resolution_file(file_path):
    
    with open(file_path, "r") as file:
        diameters = np.array(file.readline().split()[2:], dtype=float)
    data = np.loadtxt(file_path, skiprows=1)
    heights = data[:, 0]
    spatial_res = data[:, 1:]
    
    return heights, spatial_res, diameters



def tilted_cantilever(angle:float, distance:float, 
                      file_path:Union[str, Path],
                      g_steps:tuple = (-1.25, 1.25, 400), 
                      h_steps:tuple = (-1.25, 1.25, 400),
                      file_prefix:str="cantilever"
                      ):
    """create a hpt file for a tilted cantilever

    Args:
        angle (float): angle in radians
        distance (float): distance in um of plane to (0,0,0) of cantilever coordinate system
        file_path (Union[str, Path]): path to save the file
        g_steps (tuple): interval and number of steps in the g direction in um
        h_steps (tuple): interval and number of steps in the h direction in um
        file_prefix (str): prefix for the file name angle and distance get appended to the name
    """

    # this is a 3D vector, with length distance
    start_point = distance * np.array([0, np.sin(angle), np.cos(angle)])

    # vector along tilt axis
    g_vector = np.array([1, 0, 0])
    # vector perpendicular to tilt axis to define plane
    h_vector = np.array([0, np.cos(angle), -np.sin(angle)])

    file_path.mkdir(exist_ok=True, parents=True)
    file_name = file_path/f"{file_prefix}_{np.rad2deg(angle):1g}°_d={distance:3g}um.hpt"
    create_hpt_file(file_name, start_point, 
                        g_vector, h_vector, 
                        g_steps, h_steps)
    
    return file_name

def save_meta_data(file_path:Path, 
                   angle, 
                   distance,
                   tip_hole_distance, 
                   canti_thickness,
                   other=None,
                   **kwargs):
    """save meta data to a file

    Args:
        file_path  Path): path to save the file. '.yml' will be appended
        angle (float): angle in deg
        distance (float): distance in m from 0,0,0 to scanning plane
        tip_hole_distance (float): distance between tip and center of hole in m
        other
    """
    meta_data = dict()
    
    meta_data.update({
        "simulation start": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
        "angle [deg]": angle,
        "cantilever thickness [m]": canti_thickness,
        "distance 0 plane [m]": distance,
        "distance tip hole_center [m]": tip_hole_distance,
    })
    
    if other is not None:
        meta_data.update(other)
    
    meta_data_file = file_path.with_suffix(".yml")

    # Define the custom representer for NumPy scalar types
    def numpy_representer(dumper: yaml.SafeDumper, data: np.generic):
        if isinstance(data, np.generic):
            return dumper.represent_data(data.item())
        return dumper.represent_data(data)
    
    def get_dumper():
        dumper = yaml.SafeDumper
        dumper.add_representer(np.float32, numpy_representer)
        dumper.add_representer(np.float64, numpy_representer)
        dumper.add_representer(np.int32, numpy_representer)
        dumper.add_representer(np.int64, numpy_representer)
        return dumper


    with open(meta_data_file, "w") as file:
        yaml.dump(meta_data, file, Dumper=get_dumper(), 
                  sort_keys=False)
        
def load_meta_data(file_path:Union[str, Path]):
    """load meta data from a file

    Args:
        file_path (Union[str, Path]): path to save the file
    """
    meta_data_file = Path(file_path).with_suffix(".yml")
    with open(meta_data_file, "r") as file:
        meta_data = yaml.load(file, Loader=yaml.FullLoader)
        
    return meta_data

def coupling_factor(h_field, dipole_moment_unit_vector, current=1e-3):
    """calculate the coupling factor between a magnetic field and a dipole moment

    Args:
        h_field (np.ndarray): magnetic field in T (x,y,z)
        dipole_moment_unit_vector (np.ndarray): dipole moment in A*m^2
        current (float, optional): current in A. Defaults to 1e-3. (1 mA is unitary in khapaev)

    Returns:
        float: coupling factor in Hz
    """

    return  -np.tensordot(h_field * MU_0 / current, 
                         dipole_moment_unit_vector, 
                         axes=(0, 0))
    
def dipole_field(coords, dipole_moment=np.array([0, 0, 1])):
    """calculate the dipole field of a dipole moment at a certain position

    Args:
        coords (np.ndarray): coordinates in m (x,y,z)
        dipole_moment (float, optional): dipole moment in A*m^2. Defaults to 1e-3.

    Returns:
        np.ndarray: magnetic field in T (x,y,z)
    """
    
    r = np.linalg.norm(coords, axis=2)
    term1 = 3 * coords * (np.dot(coords, dipole_moment) / r**5)[:,:,None]
    term2 = dipole_moment[None,None,:] / (r**3)[:,:,None]
    
    return MU_0 / (4 * np.pi) * (term1 - term2)