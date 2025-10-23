import numpy as np
from pathlib import Path
from typing import Union
import glob
from datetime import datetime
import yaml
from matplotlib import pyplot as plt
from scipy.optimize import curve_fit
import warnings
from scipy.special import jv
from scipy.signal import savgol_filter


from evalsquid.khapaev import load_H_file, format_H_data, create_hpt_file
from evalsquid.constants import MU_0


def airy(x:np.array, A=1, x0=0):
    # if x is 0 then return A
    
    x = x-x0
    output = (2*jv(1,x)/x)**2
    output = np.nan_to_num(output, nan=1)
    return A * output

def lorentzian(x, gamma,  x0=0, A=1):
    return A * gamma**2 / ((x - x0)**2 + gamma**2)

def lorentzian_2d(x, y, gamma_x, gamma_y, x0=0, y0=0, A=1):
    return A * gamma_x * gamma_y / ((x - x0)**2 + gamma_x**2) / ((y - y0)**2 + gamma_y**2)

def gaussian(x, sigma, x0=0, A=1):
    """
    A = 1/(sigma*np.sqrt(2*np.pi)) for area = 1
    """
    return A * np.exp(-((x - x0) /sigma)**2/2)

def gaussian_2d(x, y, sigma_x, sigma_y, x0=0, y0=0, A=1):
    return A * np.exp(-(((x - x0) / sigma_x)**2 + ((y - y0) / sigma_y)**2)/2)

def gaussian_fwhm(sigma):
    # return 2 * np.sqrt(2 * np.log(2)) * sigma
    return 2.3548200450309493 * sigma

def sum_along_y(array:np.ndarray) -> np.ndarray:
    """sum along y axis

    Args:
        array (np.ndarray): array to sum

    Returns:
        np.ndarray: summed array
    """
    
    return np.sum(array, axis=0)

def sum_along_x(array:np.ndarray) -> np.ndarray:
    """sum along x axis

    Args:
        array (np.ndarray): array to sum

    Returns:
        np.ndarray: summed array
    """
    
    return np.sum(array, axis=1)

def normalize(array:np.ndarray) -> np.ndarray:
    """normalize

    Args:
        array (np.ndarray): array to normalize

    Returns:
        np.ndarray: normalized array
    """
    
    return array / np.max(array)

def rayleigh_criterion() -> float:
    return 0.15223817916259288

def get_distance_rayleigh_criterion(x, y, **kwargs):
    return get_distance_from_amplitude_modulation(x, y, rayleigh_criterion(),**kwargs)

def get_amplitude_modulation_summed(x, y, interval=0, plotting=False, y_single=None, show=True):
    """get the amplitude modulation of a peak at a certain value
    
    Args:
        x (np.ndarray): x values
        y (np.ndarray): y values
        interval (float, tuple): interval to get the modulation depth at. 
                                 If float, the closest value is taken. 
                                 If tuple, the interval is used. Defaults to 0.
        
    Returns:
        float: amplitude modulation 
    
    """
    
    # if interval is a float, find the closest value
    if isinstance(interval, (float, int)):
        index = np.argmin(np.abs(x-interval))
    else:
        # if it is an interval
        if interval[0] > interval[1]:
            interval = interval[::-1]
        
        start = np.argmin(np.abs(x-interval[0]))
        end = np.argmin(np.abs(x-interval[1]))
        
        # simple case if there is only one minimum
        if end < start:
            start, end = end, start
        if end == start:
            index = start
        else:
            index = y[start:end+1].argmin() + start
        
        # in case there is no minimum, the edges will be selected which is unwanted
        # then just take the maximum
        if (index == start or index == end) and start != end:
            index = np.argmax(y[start:end+1]) + start 
            # if the center is smaller than the maximum on both sides
            x_mid = start+(end-start)//2
            local_min = False
            if np.max(y[start:x_mid+1]) > y[x_mid] and np.max(y[x_mid:end+1]) > y[x_mid]:   
                local_min=True
                start = np.argmax(y[start:x_mid+1]) + start
                end = np.argmax(y[x_mid:end+1]) + x_mid
                index = np.argmin(y[start:end+1]) + start
            # index = np.argmin(np.abs(x-(interval[1]+interval[0])/2))
            if not local_min:
                # its a maximum so the modulation is 0
                return 0
                
            
    # print("y", y[index], np.max(y), np.max(y[start:end]), start, end, index)
    if plotting:
        plt.figure("amp_help_sum")
        plt.title(f"modulation depth M={amplitude_modulation(y, index):.2f}")
        plt.plot(x,y)
        plt.plot(x[start:end], y[start:end])
        if y_single is not None:
            plt.plot(x, y_single)
            plt.plot(x+interval[1], y_single)
        plt.axvline(x[index])
        if show:
            plt.show()
    return amplitude_modulation(y, index)

def get_amplitude_modulation(x, y, dx=0, peak_position=None, shift=None, **kwargs):
    """get the amplitude modulation of a peak at a certain value
    
    Args:
        x (np.ndarray): x values
        y (np.ndarray): y values
        dx (float): distance between peaks
        peak_position (float, optional): position of the peak. Defaults to None, where maximum is searched.
        plotting (bool, optional): whether to plot the data. Defaults to False.
        
    Returns:
        float: amplitude modulation 
    
    """
    if peak_position is None:
        peak_position = x[np.argmax(y)]
    
    if shift is None:
        if dx <= 0:
            return 0
        shift = int(dx//abs(x[1]-x[0]))
    else:
        dx = x[shift]-x[0]
    if shift > len(x)//2:
        # no information is gained for higher shifts
        return 1
    y_sum = shifted_sum(y, shift)
                
    return get_amplitude_modulation_summed(x, y_sum, 
                                           (peak_position,peak_position+dx), 
                                           y_single=y, **kwargs)

def get_distance_from_amplitude_modulation(x, y, 
                                           amp_mod:float,  
                                           return_index=False,
                                           plotting=False,
                                           plot_nan=False,
                                           **kwargs) -> float:
    """returns the distance that is needed between two peaks to get a certain amplitude modulation
    
    Args:
        x (np.ndarray): x values
        y (np.ndarray): y values the peaks needs to be centered
        amp_mod (float): amplitude modulation
    
    """
    
    # iterate over the array and shift one peak one pixel to the left each time until the modulation depth is reached.
    y = normalize(y)
    
    # sort x and y
    sorted = np.argsort(x)
    y = y[sorted]
    x = x[sorted]
    
    # cannot find amp otherwise
    if np.min(y) >= 1-amp_mod:
        print(x, y)
        plt.figure("amp_help_sum")
        plt.plot(x, y)
        plt.show()
        raise ValueError("data does not go lower than the modulation depth")
    
    if 2*y[len(y)//2] <= 1-amp_mod:
        plt.figure("amp_help_sum")
        plt.plot(x, y)
        plt.show()
        raise ValueError("the peak itself is not high enough")
    
    for i in range(len(y)//2):
        
        mod = get_amplitude_modulation(x, y, shift=i, **kwargs)    
        
        if mod > amp_mod:
            if plotting:
                get_amplitude_modulation(x, y, shift=i-1, plotting=True, show=False, **kwargs)
                get_amplitude_modulation(x, y, shift=i, plotting=True, **kwargs)
            
            if return_index:
                return x[len(x)//2+i] - x[len(x)//2], i
            return x[len(x)//2+i] - x[len(x)//2]
            
    if plotting or plot_nan:
        plt.figure("amp_help_sum")
        plt.title(f"no modulation found M={mod:.2f}")
        get_amplitude_modulation(x, y, shift=i, plotting=True, **kwargs)
    if return_index:
        return np.nan, i
    return np.nan

def get_fwhm(x, y) -> float:
    """get the full width at half maximum of a peak

    Args:
        x (np.ndarray): x values
        y (np.ndarray): y values

    Returns:
        float: full width at half maximum
    """
    
    height = 0.5*np.max(y)
        
    # find when the peak is above half max
    above_half = y > height
    # get first and last non zero index
    half_max = np.where(above_half)[0]
    
    # find the two points around the half max
    left = half_max[0]-1
    right = half_max[-1]+1
    
    return abs(x[right] - x[left])

def get_sigma(x, y, plot=False) -> float:
    """fits a gaussian and gets standard deviation sigma

    Args:
        x (_type_): _description_
        y (_type_): _description_

    Returns:
        float: _description_
    """
    
    try:
        y = normalize(y)
        popt, _ = curve_fit(lambda x, sigma, x0: gaussian(x,sigma,x0), x, y, p0=[np.max(x), 0], bounds=([0, -np.inf], [np.inf, np.inf]))
        if plot:
            plt.figure("get_sigma")
            plt.plot(x, y)
            plt.plot(x, gaussian(x, *popt))
            plt.show()
            plt.close()
    except RuntimeError:
        warnings.warn("could not fit gaussian")
        return np.nan
    return popt[0]
    
    
    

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
    
    
    J_min = array_shift[minimum_index]
    J_max = np.max(array_shift)         
    
    # print("J", J_max, J_min)
    
    return (J_max-J_min) / abs(J_max+J_min)
    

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
                      file_prefix:str="cantilever",
                      distance_unit:str="um",
                      angle_unit="°"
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
    distance_string = f"{distance:3g}".strip()
    file_name = file_path/f"{file_prefix}_{np.rad2deg(angle):1g}{angle_unit}_h={distance_string}{distance_unit}.hpt"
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

    return  np.tensordot(h_field * MU_0 / current, 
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

def shifted_sum(z, index, **kwargs):
    """Shift and sum an array

    Args:
        z (np.ndarray): signal
        index (int): number of shifted pixels

    Returns:
        _type_: _description_
    """
    return z + np.pad(z, (index, 0), mode='linear_ramp', end_values=0, **kwargs)[:len(z)]


def transform_to_dashed(coords:np.ndarray, 
                         angle:float, 
                         d_squid_sample:float=0) -> np.ndarray:
    """transform to dashed coordinate system

    Args:
        coords (np.ndarray): coordinates of the simulation
        angle (float): angle in rad
        offset (np.ndarray, optional):offset in dashed system in units of coords. Defaults to np.array([0, 0, 0]).

    Returns:
        np.ndarray: coordinates in dashed system
    """
    plane_origin = d_squid_sample * np.array([0, np.sin(angle), np.cos(angle)])
    # angle = np.pi - angle
    # coords_shift = coords - plane_origin[:, None, None]
    
    sign = np.sign(coords[1] - plane_origin[1])
    norm =  np.linalg.norm(coords[1:3] - plane_origin[1:3, None, None], axis=0)
    
    x_dash = -coords[0]
    y_dash = sign*norm 
    z_dash = np.full_like(x_dash, d_squid_sample)
    
    # this is a rotation around the x-axis by angle and a rotation around the z-axis by 180°
    # x_dash = -coords_shift[0] 
    # y_dash = -coords_shift[1]*np.cos(angle) + coords_shift[2]*np.sin(angle)
    # z_dash = coords_shift[1]*np.sin(angle) + coords_shift[2]*np.cos(angle) + d_squid_sample
    
    
    return x_dash, y_dash, z_dash

def simulation_file_to_h5(h5_file:Path, file_path:str, position_unit=1e-6, **kwargs):
    """Read files created by simulations of magnetic fields including meta_data
    
    h5_file (Path): path to the h5 file
    f (str): file name of the magnetic field file (.hpt.dat)
    position_unit (float): unit of the coordinates in simulation files. Defaults to 1e-6.
    """
    
    file_name = Path(file_path).name
    h5_file.create_group(file_name)
    
    # read meta data from sidecar file
    meta_data = load_meta_data(Path(file_path).parent/file_path.removesuffix(".dat"))
    h5_file[file_name].attrs.update(meta_data)
    
    # important to use field_scale_factor=1e6 because h_data is in A/m and we calculated in mA/nm not mA/um
    h_data = format_H_data(load_H_file(file_path, usecols=range(6)), spatial_sep=3, position_scale_factor=position_unit, field_scale_factor=1e-3/position_unit)           
    
    # extract values from meta data
    angle = np.deg2rad(meta_data["angle [deg]"])
    distance = meta_data["distance 0 plane [m]"]
    tip_hole_distance = meta_data["distance tip hole_center [m]"]
    cantilever_thickness = meta_data["cantilever thickness [m]"]
    d_squid_sample = meta_data["distance squid plane [m]"]
    
    # calculate the coordinate system of the scanning
    
    coupling_z = coupling_factor(h_data[3:], 
                                    -np.array([0, np.sin(angle), np.cos(angle)]) # e_z'
                                    )
    coupling_y = coupling_factor(h_data[3:],
                                    np.array([0, np.cos(angle), -np.sin(angle)]) # e_y'
                                    )
    coupling_x = coupling_factor(h_data[3:],
                                    -np.array([1, 0, 0]) # e_x'
                                    )
    coupling = np.stack((coupling_x, coupling_y, coupling_z), axis=0) 
    h5_file[file_name].create_dataset("coupling factor Phi_mu [T per A]", data=coupling)
    
    x_dash, y_dash, z_dash = transform_to_dashed(h_data[:3], angle, d_squid_sample=d_squid_sample)
    coords_dashed = np.stack((x_dash, y_dash, z_dash), axis=-1)
    
    h5_file[file_name].create_dataset("x' [m]", data=x_dash)
    h5_file[file_name].create_dataset("y' [m]", data=y_dash)
    
    # get plane of squid in which is scanned
    dipole_field_z = dipole_field(coords_dashed, dipole_moment=np.array([0, 0, 1]))
    dipole_field_y = dipole_field(coords_dashed, dipole_moment=np.array([0, 1, 0]))
    dipole_field_x = dipole_field(coords_dashed, dipole_moment=np.array([1, 0, 0]))
    h5_file[file_name].create_dataset("B_dipole_x(x',y',d_sq_pl) [T]", data=dipole_field_x)
    h5_file[file_name].create_dataset("B_dipole_y(x',y',d_sq_pl) [T]", data=dipole_field_y)
    h5_file[file_name].create_dataset("B_dipole_z(x',y',d_sq_pl) [T]", data=dipole_field_z)
    h5_file[file_name].attrs.update(meta_data)
    
    # magentic field but at the angle of the cantilever
    if angle != 0:
        B_tilt_z = np.dot(dipole_field_z, np.array([0, np.sin(angle), np.cos(angle)]))
        B_tilt_y = np.dot(dipole_field_x, np.array([0, np.sin(angle), np.cos(angle)]))
        B_tilt_x = np.dot(dipole_field_y, np.array([0, np.sin(angle), np.cos(angle)]))
        h5_file[file_name].create_dataset("B_dipole_angle_z(x',y',d_sq_pl) [T]", 
                                        data=B_tilt_z)
        h5_file[file_name].create_dataset("B_dipole_angle_y(x',y',d_sq_pl) [T]", 
                                        data=B_tilt_y)
        h5_file[file_name].create_dataset("B_dipole_angle_x(x',y',d_sq_pl) [T]", 
                                        data=B_tilt_x)
