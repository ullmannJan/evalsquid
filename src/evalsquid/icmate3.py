"""
Module that contains most of the functionality of IcMate Plotting

"""

#imports
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
import re
import warnings
import vispy.plot as vp
from vispy import color
import os
from functools import cache
from time import perf_counter
from scipy.optimize import curve_fit
from scipy.signal import savgol_filter, find_peaks
from itertools import groupby
from scipy.interpolate import griddata



from evalsquid.strings import print_unit, print_name_value_unit, tex_, num_2_si_factor, print_value_unit
from evalsquid.plotting import plot_env
from evalsquid.physics import get_critical_current_idx, get_offset
from evalsquid.utils import printProgressBar

def generate_V_phi(main_dir, 
                   constant_current = ("I_bias", 0),
                   variable_current = ("I_term", 0),
                   voltage_index = 1,
                   files_generated="files_generated.txt",
                   sweep = '+', 
                   coil_factor = 1, 
                   offsets=0,
                   voltage_factor = 1):
    # TODO: implement the generation of V(phi) data
    raise NotImplementedError("This function is not implemented yet")
    
    if voltage_index < 1:
        raise ValueError("Voltage index must be greater than 0")
    
    # raise NotImplementedError("This function is not implemented yet")
    main_dir = Path(main_dir)
    
    files = load_files_generated(main_dir, files_generated=files_generated)*1e-6
    n_coil, n_term = files.shape[:2]
    
    if constant_current[0] == "I_bias":
        I_bias = constant_current[1]
        I_terms = variable_current[1]
        
    
    elif constant_current[0] == "I_term":
        I_term = constant_current[1]
        I_biases = variable_current[1]
        
        term_idcs = np.argmin(np.abs(files[:,:,1]-I_term), axis=1)
       
        # print(flat_files)

    
def load_V_phi(data_dir:str|Path, 
               sort=True):
    """load V(phi) data that is exported by the V(phi)-tab of IcMate3

    Args:
        data_dir (str | Path): directory where the V(phi) data is stored
        sort (bool, optional): sort the data by the constant currents. Defaults to True.
    Returns:
        tuple[np.array, np.array, np.array, np.array, np.array]: 
            I_coils: coil currents, nxm m=len(phi_coils)
            V_s: voltage data, nxm
            const_currents: constant currents of each IV measurement, nxm 
            sweeps: bool array that tells if the sweep was + or -, nx1
            avg_const_currents: constant current based on the filename nx1
    """
    files = [f for f in data_dir.iterdir() if f.is_file()]
    num = len(files)
    probe = np.loadtxt(files[0])
    
    V_s = np.empty((num, probe.shape[0]))
    I_coils = np.empty_like(V_s)
    const_currents = np.empty_like(V_s)
    sweeps = np.empty((num), dtype=bool)
    avg_const_currents = np.empty((num))
    for i, file in enumerate(files):
        found = re.findall(r'[+-]?\d*[.]?\d+', file.name)
        swp = re.search(r'swp[+-]', file.name).group()
        sweeps[i] = swp[-1] == '+'
        avg_const_currents[i] = float(found[-1])
        
        data = np.loadtxt(file)
        I_coils[i] = data[:,0]
        const_currents[i] = data[:,1]
        V_s[i] = data[:,2]
        
        # sanity check
        if abs(avg_const_currents[i]-np.mean(const_currents[i])) > 1e-3:
            raise Exception("average constant current does not match the data")
    
    if sort:
        sort_idx = np.argsort(avg_const_currents)
        I_coils = I_coils[sort_idx]
        V_s = V_s[sort_idx]
        const_currents = const_currents[sort_idx]
        sweeps = sweeps[sort_idx]
        avg_const_currents = avg_const_currents[sort_idx]
    
    return I_coils/1e6, V_s/1e3, const_currents/1e6, sweeps, avg_const_currents/1e6

def plot_V_phi(data_dir, 
               plot_sweep = '+',
               coil_factor = 1,
               ax=None,
               units=(1e-6, 1e-3, 1e-6),
               figsize=(5,3),
               transform_axis=(0,0,1,1), show=False, close=True, tight_layout=False, save_loc=None, grid=True,
               which_lines=slice(0, None),
               **plot_kwargs):
    """
    plot V(phi) data that is exported by the V(phi)-tab of IcMate3
    
    Parameters
    ----------
    data_path: str/pathlib.Path
        Path to folder of extracted V(phi) files
    plot_sweep: str 
        either "+-" "+" "-" are options that choose the sweep(s) to be plotted
    coil_factor: num
        factor to scale x-axis
    which_lines: slice()/list/array/int
        which lines to plot
    """
    if ax is None:
        _, ax = plt.subplots(figsize=figsize)
    
    files = [f for f in data_dir.iterdir() if f.is_file()][which_lines]
    I_vars = []
    I_consts = []
    for file in files:
        found = re.findall(r'[+-]?\d*[.]?\d+', file.name)
        I_vars.append(float(found[-1]))
        I_consts.append(float(found[1]))
        swp = re.search(r'swp[+-]', file.name).group()
        
        a = np.loadtxt(file)
        if swp[-1] in plot_sweep:    
            ax.plot(a[:,0]*1e-6*coil_factor/units[0], a[:,2]*1e-3/units[2], label= f"{found[-1]} {swp}", **plot_kwargs)
    
    current_type = "bias" if found[0] == "1" else "term"
    plt.title("$" +  print_value_unit(np.min(I_vars), r"\micro\ampere", add_tex=False, round_digits=2) + 
              "< I_\mathrm{bias} <" + print_value_unit(np.max(I_vars), r"\micro\ampere", add_tex=False, round_digits=2) 
              + "$ with $" + print_name_value_unit("I", sub=current_type, value=np.mean(I_consts), unit=r"\micro\ampere", add_tex=False, round_digits=2) + "$",
              fontsize=11)
    if coil_factor != 1:
        ax.set_xlabel(r"$B$ "+ print_unit(num_2_si_factor(units[0])+r"\tesla"))
    else:
        ax.set_xlabel(r"$I_{\text{coil}}$ "+ print_unit(num_2_si_factor(units[0])+r"\ampere"))
    ax.set_ylabel(r"$V$ "+ print_unit(num_2_si_factor(units[2])+r"\volt"))
    if len(I_vars) < 15:
        ax.legend(loc='center left', bbox_to_anchor=(1, 0.5))
    plot_env(ax=ax, transform_axis=transform_axis, show=show, grid=grid, close=close, tight_layout=tight_layout)
    return ax

def load_IcMatrix(file_path, delimiter=";", **kwargs) -> np.ndarray:
    return np.genfromtxt(file_path, delimiter=delimiter, **kwargs)

def save_IcMatrix(file_path, data,
                  scale_factor=1e6, 
                  voltage_scale_factor=1e3,
                  delimiter=";", 
                  **kwargs):
    # if it is a formated matrix
    pos_file_path = Path(file_path)
    pos_file_path.parent.mkdir(parents=True, exist_ok=True)
    neg_file_path = pos_file_path.with_stem("-"+pos_file_path.stem)
    
    if isinstance(data, tuple) and len(data) == 3:
        # reverse every second block of i_terms
        new_coil = data[0].copy()
        new_term = data[1].copy()
        new_crit = data[2].copy()
        new_coil[1::2,:] = new_coil[1::2,::-1]
        new_term[1::2,:] = new_term[1::2,::-1]
        new_crit[1::2,:] = new_crit[1::2,::-1]
        new_crit = np.reshape(new_crit, (-1, new_crit.shape[2]))

        outdata = np.vstack((new_coil.flatten(), 
                             new_term.flatten(),
                             new_crit.T)).T
        outdata[:,:3] *= scale_factor
        outdata[:,5:] *= voltage_scale_factor
        np.savetxt(pos_file_path, outdata, delimiter=delimiter, **kwargs)
    # if it is a simple list
    elif len(data.shape) == 2:
        np.savetxt(pos_file_path, data[:,:3], delimiter=delimiter, **kwargs)
        # if negative ic was also measured
        if data.shape[1] == 4:
            np.savetxt(neg_file_path, data[:,[0,1,3]], delimiter=delimiter, **kwargs)
    else:
        raise Exception("Data has wrong shape")
    
def format_IcMatrix(data, 
                  scale_factor=1e-6,
                  voltage_scale_factor=1e-3,
                  reverse_every_second=True,
                  repair=None, 
                  interv_i_term=None, 
                  interv_i_coil=None, 
                  sort_i_coil=False,
                  sort_i_term=False,
                  interp=False, 
                  interp_steps=(900,1100), 
                  interp_method="cubic",
                  **kwargs) -> tuple[np.array, np.array, np.ma.array]:
    """
    load data from Ic files generated by IcMate3 and reshape into original shape
    
    Parameters
    ----------
    data: np.array
        data from loading icmatrix
    repair: None/Tuple()
        shape, interval_coil, interval_term as tuple of tuples to repair data because Icmate3 does not save the necessary files
    interp: bool
        whether to interpolate between points. The resolution can be determined with steps
    scale_factor: float
        factor to scale currents
    voltage_scale_factor: float
        factor to scale the voltage data to SI units
    interv_i_term: tuple(float, float)
        interval of I_terminal in SI where to extract the data and where to perform the interpolation
    interv_i_coil: tuple(float, float)
        interval of I_coil in SI where to extract the data and where to perform the interpolation
    steps: tuple(int, int)
        x and y steps to interpolate for. This setting is only used with interp=True
    interp_method: str
        interpolation method used for interpolating the grid. 
        Possibilities are all options that can be used in scipy.interpolate.griddata() 
        This setting is only used with interp=True.
    kwargs: dict
        other arguments for griddata()
    """
    if sort_i_coil and sort_i_term:
        raise Exception("You can only sort by one axis")
   
    if sort_i_term:
        data = data[data[:,1].argsort(kind='mergesort')]
    if sort_i_coil:
        data = data[data[:,0].argsort(kind='mergesort')]
    
    I_coils = data[:,0]
    I_terms = data[:,1]
    I_crits = data[:,2:]

    if repair is None:
        grouped_Icoils = np.array([len(list(y)) for _,y in groupby(I_coils)])
        _, I_coil_nums  = np.unique(I_coils, return_counts=True)
        
        if grouped_Icoils[0] == I_coil_nums[0]:
            # creating bigger array
            x_dim = len(I_coil_nums)
            y_dim = I_coil_nums[0]
            # y_dim = np.ceil(len(I_coils)/x_dim).astype(int)
            shape = (x_dim, y_dim)
            
            I_coils_larger = np.empty((x_dim,y_dim))
            I_terms_larger = np.empty((x_dim,y_dim))
            I_crits_larger = np.full((x_dim,y_dim, I_crits.shape[1]), np.nan)
            
            I_coils_larger.flat[:len(I_coils)] = I_coils
            I_terms_larger.flat[:len(I_terms)] = I_terms
            for i in range(I_crits.shape[1]):
                I_crits_larger[:,:,i].flat[:len(I_crits)] = I_crits[:,i]
            
            # replace last row coils and terms with known ones
            I_coils_larger[-1,:] = I_coils_larger[-1,0]
            if x_dim%2 == 1:
                I_terms_larger[-1,:] = I_terms_larger[0,:]
            else:
                I_terms_larger[-1,:] = I_terms_larger[1,:]
                
            I_coils = I_coils_larger
            I_terms = I_terms_larger
            I_crits = np.ma.masked_equal(I_crits_larger, np.nan)
      
        # check that all groups have same length
        # this part is basically deprecated
        elif (grouped_Icoils[:-1] != grouped_Icoils[0]).any():
            # get index where the groups change
            idx = np.where(grouped_Icoils[:-1] != grouped_Icoils[0])[0]
            raise Exception('some coil currents appear more often than others')          
        elif grouped_Icoils[0] != grouped_Icoils[-1]:
            n = grouped_Icoils[-1]
            print(f"removing last {n} rows of IcMatrix")

            I_coils = I_coils[:-n]
            I_terms = I_terms[:-n]
            I_crits = I_crits[:-n]
        
            n_i_terms = int(np.average(grouped_Icoils))
            n_i_coils = int(len(I_coils)//n_i_terms+1)
            shape = (n_i_coils,n_i_terms)
        
            I_coils.reshape(shape)
            I_terms.reshape(shape)
            I_crits.reshape(shape)
        else:
            assert len(I_coils)%np.average(grouped_Icoils) == 0, "somehow the data is inconsistent"


        # resort the data to make it consistent (reverse every second, because i_term was reversed)
        if reverse_every_second:
            I_coils[1::2,:] = I_coils[1::2,::-1]
            I_terms[1::2,:] = I_terms[1::2,::-1]
            I_crits[1::2,:] = I_crits[1::2,::-1]

    else:
        if len(repair) == 2:
            shape = repair
            interval_coil = (np.min(I_coils), np.max(I_coils))
            interval_term = (np.min(I_terms), np.max(I_terms))
        else:
            shape, interval_coil, interval_term = repair
        
        # repair I_coil
        # replace empty coil data with coils
        I_coils = np.reshape(I_coils, shape)
        # replace 0s by np.nan
        I_coils[I_coils == 0] = np.nan
        amax = np.nanmax(I_coils,axis=1)
        amin = np.nanmin(I_coils,axis=1)
        I_coils_1D = np.where(-amin > amax, amin, amax)
        # checking if there are zeros in the I_coils_1D
        if np.isnan(I_coils_1D).any():
            # replacing files with no data
            I_coils_1D = np.where(np.isnan(I_coils_1D), np.linspace(*interval_coil, shape[0]), I_coils_1D)
            warnings.warn("there are some parts in the data where no I_coil can be identified. Using linear generated I_coils in those places")
        for i, i_coil in enumerate(I_coils_1D):
            I_coils[i,:] = i_coil

        # repair I_terms
        I_terms = np.reshape(I_terms, shape)
        # reverse every 2nd
        if reverse_every_second:
            I_terms[1::2,:] = I_terms[1::2,::-1]
        # replace 0s by np.nan
        I_terms[I_terms == 0] = np.nan
        I_term_1D = np.nanmean(I_terms, axis=0)
        # checking if there are zeros/nans in the I_term_1D
        if np.isnan(I_term_1D).any():
            I_term_1D = np.where(np.isnan(I_term_1D), np.linspace(*interval_term, shape[1]), I_term_1D)
            warnings.warn("Automatic I_term repair could not identify all I_terms. Using linear generated I_term in those places")
        # put this 1D thing on everything where I_terms = nan
        I_terms = np.where(np.isnan(I_terms), I_term_1D[np.newaxis,:] ,I_terms)

        I_crits = np.reshape(I_crits, (*shape, I_crits.shape[1]))
        if reverse_every_second:
            I_crits[1::2,:] = I_crits[1::2,::-1]
        I_crits = np.ma.masked_equal(I_crits, 0)

    # SI units
    I_coils *= scale_factor
    I_terms *= scale_factor
    I_crits[:,:,0] *= scale_factor
    if I_crits.shape[2] > 1:
        I_crits[:,:,3:] *= voltage_scale_factor

    if interp:
            #cutting to correct size
        if interv_i_coil is None:
            interv_i_coil = (np.nanmin(I_coils), np.nanmax(I_coils))      
        if interv_i_term is None:
            interv_i_term = (np.nanmin(I_terms), np.nanmax(I_terms))

        # interpolating data
        coil_steps, term_steps = interp_steps

        I_coil = np.linspace(*interv_i_coil, coil_steps)
        I_term = np.linspace(*interv_i_term, term_steps)
        X,Y = np.meshgrid(I_coil, I_term)

        I_crits = griddata((np.ravel(I_coils), np.ravel(I_terms)), np.ravel(I_crits),(X,Y), interp_method, **kwargs)
        I_coils = X.T
        I_terms = Y.T
        I_crits = I_crits.T[:,:,np.newaxis]
    else:

        #cutting to correct size
        if interv_i_coil is None:
            min_coil_idx = 0
            max_coil_idx = None
        else:
            min_coil_idx = np.unravel_index(np.argmin(np.abs(I_coils-interv_i_coil[0])), shape)[0]
            max_coil_idx = np.unravel_index(np.argmin(np.abs(I_coils-interv_i_coil[1])), shape)[0]
            # in case interv_i_coil is given in the wrong order
            if min_coil_idx > max_coil_idx:
                min_coil_idx, max_coil_idx = max_coil_idx, min_coil_idx
        if interv_i_term is None:
            min_term_idx = 0
            max_term_idx = None
        else:
            min_term_idx = np.unravel_index(np.argmin(np.abs(I_terms-interv_i_term[0])), shape)[1]
            max_term_idx = np.unravel_index(np.argmin(np.abs(I_terms-interv_i_term[1])), shape)[1]
            
            # in case interv_i_term is given in the wrong order
            if min_term_idx > max_term_idx:
                min_term_idx, max_term_idx = max_term_idx, min_term_idx
        I_coils = I_coils[min_coil_idx:max_coil_idx, min_term_idx:max_term_idx]
        I_terms = I_terms[min_coil_idx:max_coil_idx, min_term_idx:max_term_idx]
        I_crits = I_crits[min_coil_idx:max_coil_idx, min_term_idx:max_term_idx]
    
    return I_coils, I_terms, I_crits

def combine_IcMatrix_along_coil(ic_matrix_1, ic_matrix_2):
    """Combine two IcMatrices into one
    
    Only works if terminal sweep is not changed between them
    and you do it after format_IcMatrix() has been applied
    """
    
    shape_1 = ic_matrix_1[0].shape
    shape_2 = ic_matrix_2[0].shape
    
    # determine if the terminal sweep is the same
    if shape_1[1] != shape_2[1]:
        raise Exception("The terminal sweep is not the same")
    
    coils_1 = ic_matrix_1[0][:,0]
    coils_2 = ic_matrix_2[0][:,0]
    
    # cut nan columns
    if coils_1[-1] < coils_2[-1]:
        cut_nans = np.isnan(ic_matrix_1[2][-1, :]).any()
        if cut_nans:
            coils_1 = coils_1[:-1]
            ic_matrix_1 = (ic_matrix_1[0][:-1, :],
                           ic_matrix_1[1][:-1, :],
                           ic_matrix_1[2][:-1, :])
            cut_nans += 1
    else:
        cut_nans = np.isnan(ic_matrix_2[2][-1, :]).any()
        if cut_nans:
            coils_2 = coils_2[:-1]
            ic_matrix_2 = (ic_matrix_2[0][:-1,:],
                           ic_matrix_2[1][:-1,:],
                           ic_matrix_2[2][:-1,:])
            cut_nans += 1
        
    # sort the coils as a combined array
    combined_coils = np.concatenate((coils_1, coils_2))
    sort_idxs = np.argsort(combined_coils)
    
    # create placeholders for the new matrices
    new_coils = np.empty((shape_1[0]+shape_2[0]-cut_nans, shape_1[1]))
    new_terms = np.empty((shape_1[0]+shape_2[0]-cut_nans, shape_1[1]))
    new_crits = np.empty((shape_1[0]+shape_2[0]-cut_nans, shape_1[1]))

    new_coils = np.concatenate((ic_matrix_1[0], ic_matrix_2[0]))[sort_idxs,:]
    new_terms = np.concatenate((ic_matrix_1[1], ic_matrix_2[1]))[sort_idxs,:]
    new_crits = np.concatenate((ic_matrix_1[2], ic_matrix_2[2]))[sort_idxs,:]
    
    return new_coils, new_terms, new_crits 


def combine_IcMatrix_along_term(ic_matrix_1, ic_matrix_2):
    """Combine two IcMatrices into one
    
    Only works if coil sweep is not changed between them
    and you do it after format_IcMatrix() has been applied
    """
    
    shape_1 = ic_matrix_1[0].shape
    shape_2 = ic_matrix_2[0].shape
    
    # determine if the coil sweep is the same
    if shape_1[0] != shape_2[0]:
        raise Exception("The coil sweep is not the same")
    
    terms_1 = ic_matrix_1[1][0,:]
    terms_2 = ic_matrix_2[1][0,:]
    
    # cut nan columns
    if terms_1[-1] < terms_2[-1]:
        if np.isnan(ic_matrix_1[2][:,-1]).any():
            terms_1 = terms_1[:-1]
            ic_matrix_1 = (ic_matrix_1[0][:,:-1],
                            ic_matrix_1[1][:,:-1],
                            ic_matrix_1[2][:,:-1])
            print('cutting')
    else:
        if np.isnan(ic_matrix_2[2][:,-1]).any():
            terms_2 = terms_2[:-1]
            ic_matrix_2 = (ic_matrix_2[0][:,:-1],
                        ic_matrix_2[1][:,:-1],
                        ic_matrix_2[2][:,:-1])
            print('cutting')
        
    # sort the coils as a combined array
    combined_terms = np.concatenate((terms_1, terms_2))
    sort_idxs = np.argsort(combined_terms)
    
    # create placeholders for the new matrices
    new_coils = np.empty((shape_1[0], shape_1[1]+shape_2[1]))
    new_terms = np.empty((shape_1[0], shape_1[1]+shape_2[1]))
    new_crits = np.empty((shape_1[0], shape_1[1]+shape_2[1]))

    new_coils = np.concatenate((ic_matrix_1[0], ic_matrix_2[0]), axis=1)[:,sort_idxs]
    new_terms = np.concatenate((ic_matrix_1[1], ic_matrix_2[1]), axis=1)[:,sort_idxs]
    new_crits = np.concatenate((ic_matrix_1[2], ic_matrix_2[2]), axis=1)[:,sort_idxs]
    
    return new_coils, new_terms, new_crits
    

def load_PhiMax(filepath, 
                I_0=None, 
                mod_width=None,
                manual=None,
                interv_i_term=None,
                **load_kwargs):
    """
    A function to load the max_Ic_values.txt file
    First column is the attribute of the point:
    0: disregarded
    1: upper PhiMax
    2: lower PhiMax
    
    Parameters
    ----------
    filepath: str/pathlib.Path
        path to max_Ic_values.txt
    I_0: float
        in Ampere
    mod_width: float
        in Ampere
    interv_i_term: None, tuple(num,num)
        interval of i_term used for loading the phimax curve
    
    Returns
    -------
    np.array
        (4-8)xN array with Phimax_status, I_coil, I_term, I_crit in SI units
    """
    data = np.genfromtxt(filepath, **load_kwargs)
    attributes = np.zeros(len(data))
    if data.shape[1] > 3:
        attributes = np.where(np.logical_and(data[:,3] == 1, data[:,4] == 0), 1, attributes)
        attributes = np.where(np.logical_and(data[:,3] == 0, data[:,4] == 1), 2, attributes)
    data = np.hstack((attributes[:, np.newaxis], data))

    if interv_i_term is None:
        min_term_idx = 0
        max_term_idx = len(data)
    else:
        min_term_idx = np.argmin(np.abs(data[:,2]-interv_i_term[0]))
        max_term_idx = np.argmin(np.abs(data[:,2]-interv_i_term[1]))
    #generate output
    output = data[min_term_idx:max_term_idx,:]
    
    # normalize if given
    output[:,1:4] *= 1e-6
    
    if mod_width is not None:
        output[:,1] = output[:,1]/mod_width
    if I_0 is not None:
        output[:,2:4] = output[:,2:4]/I_0
        
    if manual is not None:
        output[:,0] = np.zeros_like(output[:,0])
        bottom, demarcation, top = manual
        output[bottom:demarcation,0] = 1
        output[demarcation:top,0] = 2    
    
    return output.T

def plot_IcMatrix(I_coil, I_term, I_crit, 
                  coil_factor=1,
                  second_coil_factor=None,
                  term_factor=1,
                  crit_factor=1,
                  units = (1,1,1),
                  ax=None,
                  rotatable=None,
                  colorbar=True,
                  cmap='jet',
                  shading='nearest',
                  Ic_data_index = 0,
                  zlabel=None,
                  figsize=(5,4), 
                  show=False, close=True, tight_layout=False, save_loc=None,
                  transform_axis=(0, 0, 1, 1),
                  return_plotting_objects=False,
                  **plot_params):
    """
    plot IcMatrix
    
   Parameters
    ----------
    I_coil: np.array
        I_coil as created from format_IcMatrix()
    I_term: np.array
        I_term as created from format_IcMatrix()
    I_crit: np.array
        I_crit as created from format_IcMatrix()
    coil_factor: double, optional
        Factor to calculate B-field from coil current. Default is 1.
    second_coil_factor: None or float, optional
        Factor for phi_0 axis at top, usually 1/mod_width. Default is None.
    term_factor: double, optional
        Factor to normalize terminal current. Default is 1.
    crit_factor: double, optional
        Factor to normalize critical current. Default is 1.
    units: tuple of int, optional
        Tuple containing units for I_coil, I_term, and I_crit. Default is (1,1,1).
    ax: matplotlib.axes.Axes or None, optional
        Axes object to draw the plot onto. Default is None.
    rotatable: None or str, optional
        Option for rotatable view of icmatrix via "vispy" or "matplotlib". Default is None.
    colorbar: bool, optional
        Whether to show colorbar. Default is True.
    cmap: str or matplotlib.colors.Colormap, optional
        Colormap for matplotlib. Default is 'jet'.
    shading: str, optional
        Option for plt.pcolormesh(). Default is 'nearest'.
    figsize: tuple of float, optional
        Size of the figure. Default is (5,4).
    show: bool, optional
        Whether to show the figure at the beginning. Default is False.
    close: bool, optional
        Whether to close the figure at the end. Default is True.
    tight_layout: bool, optional
        Whether to use plt.tight_layout or not, can not be used together with scale_axis. Default is False.
    save_loc: str, pathlib.Path or None, optional
        Location where to save the diagram. If None, nothing is saved. Default is None.
    transform_axis: tuple of float, optional
        Tuple that contains x_shift, y_shift, x_scale, y_scale to transform axis. Default is (0, 0, 1, 1).
    return_plotting_objects: bool, optional
        Whether to return the heatmap object. Default is False.
    **plot_params: dict, optional
        Other options for pcolormesh().
    """

    # we ignore other data contained in there
    I_crit = I_crit[:,:,Ic_data_index]
    
    if ax is None:
        if rotatable is None:
            _, ax = plt.subplots(figsize=figsize)
        elif 'vispy' not in rotatable :
            _, ax = plt.subplots(figsize=figsize, subplot_kw={"projection": "3d"})

    match rotatable:
        case "matplotlib":
            heatmap = ax.plot_surface(I_coil*coil_factor/units[0], I_term*term_factor/units[1], I_crit*crit_factor/units[2],
                                    cmap=cmap, rcount=len(I_coil), ccount=len(I_term), **plot_params)
            ax.view_init(20, 115, 0)
        case "vispy":

            vp_fig = vp.Fig()
            cnorm = I_crit / abs(np.amax(I_crit))
            c = color.get_colormap("jet").map(cnorm)
            c.reshape(I_coil.shape + (-1,))

            surface = vp_fig[0, 0].surface(zdata=I_crit*crit_factor/units[2],
                                        #    x=I_coil*coil_factor/units[0], 
                                        #    y=I_term*term_factor/units[1], 
                                           shading=None) # shading='smooth' or None
                        
            surface.mesh_data.set_vertex_colors(c) # but explicitly setting vertex colors does work?
            # surface.shading_filter.shininess = 5
            # surface.shading_filter.diffuse_coefficient = 0.8
            # surface.shading_filter.specular_coefficient = 0.2
            # surface.shading_filter.light_dir = [0,0,-1]

            vp_fig.show(run=True)
        case _:
            heatmap = ax.pcolormesh(I_coil*coil_factor/units[0], I_term*term_factor/units[1], I_crit*crit_factor/units[2],
                    # vmin=vmin,
                    # vmax=vmax, 
                    cmap=cmap, shading=shading, **plot_params)
            
    #colorbar and title only if it is not displayed in vispy
    cbar = None
    if rotatable != 'vispy' and colorbar:
        cbar = plt.colorbar(heatmap)
        if crit_factor == 1:
            if zlabel == "voltage":
                zlabel = r"$V_{\text{crit}}$"+ print_unit(num_2_si_factor(units[2])+r"\volt")
            else:
                zlabel= r"$I_{\text{crit}}$ " + print_unit(num_2_si_factor(units[2])+r"\ampere")
            cbar.set_label(zlabel)
        else:
            if zlabel == "voltage":
                zlabel = r"$v_{\text{crit}}$"
            else:
                zlabel = r"$i_{\text{crit}}$"
            cbar.set_label(zlabel)

    if coil_factor == 1:
        ax.set_xlabel(r"$I_{\text{coil}}$ " + print_unit(num_2_si_factor(units[0])+r"\ampere"))
    else:
        ax.set_xlabel(r"$B$ " + print_unit(num_2_si_factor(units[0])+r"\tesla"))
    if second_coil_factor is not None:
        f = lambda x: x/coil_factor*second_coil_factor*units[0]
        g = lambda x: x/coil_factor/second_coil_factor*units[0]
        ax2 = ax.secondary_xaxis("top", functions=(f,g), zorder=1)
        ax2.set_xlabel(print_name_value_unit("\phi", "a", unit=r"\Phizero"), va='bottom')
        ax.tick_params(top=False, which='both')
        ax2.tick_params(axis="x", direction='in', which='both')
    if term_factor == 1:
        ax.set_ylabel(r"$I_{\text{term}}$ " + print_unit(num_2_si_factor(units[1])+r"\ampere"))
    else:
        ax.set_ylabel(r"$i_{\text{term}}$")
        
    plot_env(close=False,
             show=False,
             ax = cbar.ax,
             transform_axis=transform_axis,)

    plot_env(show=show, 
        close=close, 
        tight_layout=tight_layout, 
        save_loc=save_loc, 
        ax=ax, 
        transform_axis=transform_axis)
    
    if return_plotting_objects:
        return ax, heatmap, cbar
    else:
        return ax
    
def get_icmatrix_file_name(volt_crit, voltage_name, offset_string="_offs_corr", adap_string="_adap", neg=False):
    
    volt_crit_string = f"{volt_crit*1e6:.1f}"
    if volt_crit_string.endswith(".0"):
        volt_crit_string = volt_crit_string[:-2]
    ic_folder = fr"Ic(It2_Icoil)_crit+-{volt_crit_string}uV{offset_string}{adap_string}"
    ic_file = Path(ic_folder)/fr"{neg}Ic{voltage_name}(It2_Icoil)_crit{neg}{volt_crit_string}uV{offset_string}{adap_string}.txt"
    return ic_file

def plot_IcMatrix_maxima(phi_max_data,
                         ax=None,
                         figsize=(6,5),
                         rotatable=False,
                         coil_factor=1,
                         term_factor=1,
                         crit_factor=1,
                         units=(1,1,1),
                         label="$\Phi^\mathrm{max}$",
                         colors = ["black", "white", "darkgrey"],
                         show=False, close=True, tight_layout=False, save_loc=None,
                         transform_axis=(0, 0, 1, 1),
                         **scatter_kwargs):
    """
    plot maxima in IcMatrix
    
    Parameters
    ----------
    phi_max_data: np.array
        phi_max_data from get_IcMatrix_maxima
    ax: plt.axis
        axis in which the phimax is plotted
    rotatable: bool
        make it rotatable or not
    max_algorithm: str
        which algorithm to use for maxima search
    coil_factor: double
        calculate B-field from coil current
    term_factor: double
        normalization of I_term
    crit_factor: double
        normalization of I_crit
    label: str
        label of the curve
    **scatter_kwargs: dict
        arguments for plt.scatter"""
        
    # set defaults for scatter_kwargs
    scatter_kwargs_defaults = dict(s=4, 
                                   marker=".")
    scatter_kwargs = scatter_kwargs_defaults | scatter_kwargs    
    
    if ax is None:
        if rotatable:
            _, ax = plt.subplots(figsize=figsize, subplot_kw={"projection": "3d"})
        else:
            _, ax = plt.subplots(figsize=figsize)
            
    types, coil_max, term_max, crit_max = phi_max_data[:4]
    
    if rotatable:
        for i, t in enumerate(np.unique(types)):
            ix = np.where(types == t)
            ax.scatter(coil_max[ix]*coil_factor/units[0], 
                       term_max[ix]*term_factor/units[1], 
                       crit_max[ix]*crit_factor/units[2],
                       color=colors[i], 
                       label=label, 
                       **scatter_kwargs)
    else:
        for i, t in enumerate(np.unique(types)):
            ix = np.where(types == t)
            ax.scatter(coil_max[ix]*coil_factor/units[0], 
                       term_max[ix]*term_factor/units[1], 
                       color=colors[i],
                       label=label, 
                       **scatter_kwargs)
            
    plot_env(show=show, 
        close=close, 
        tight_layout=tight_layout, 
        save_loc=save_loc, 
        ax=ax, 
        transform_axis=transform_axis)
    
    return ax   
    
    
def get_IcMatrix_maxima(I_coil, I_term, I_c_data, 
                        max_algorithm=None, 
                        demarcation=None,
                        manual=None):
    
    # we ignore other data contained in there
    if len(I_c_data.shape) > 2:
        I_crit = I_c_data[:,:,0]
    
    match max_algorithm:
        case "simple":
            # just get the maximum value per I-term
            max_ind = np.argmax(I_crit, axis=0)
            
        case ('cut_coil', float(), float()):
            # create a fairly wide tunnel around the Phi_max curve
            _, percentage_left, percentage_right = max_algorithm
            # find some starting point in the middle
            n_i_coil, _ = I_crit.shape
            cut_left = int(n_i_coil*percentage_left)
            cut_right = int(n_i_coil*percentage_right)
            max_ind = np.argmax(I_crit[cut_left:n_i_coil-cut_right,:], axis=0)+cut_left
            
        case ('tunnel_following', int()) | ('tunnel_following', int(), bool()):
       
            # fit a parabola to the tunnel and find the maximum
            if len(max_algorithm) == 2:
                _, tunnel_width = max_algorithm
                smoothing = False
            else:
                _, tunnel_width, smoothing = max_algorithm
            
            coil_steps, term_steps = I_crit.shape
            max_ind = np.zeros(term_steps, dtype=int)
            tunnel_width_half = tunnel_width//2
            # go to middle of the contour plot
            current_coil_idx = coil_steps//2
            # upper cpr
            for term_idx in range(term_steps//2, term_steps):
                min_tunnel = min(term_steps-2,max(0, current_coil_idx-tunnel_width_half))
                max_tunnel = max(1, min(coil_steps-1, current_coil_idx+tunnel_width_half))
                tunnel_values = I_crit[min_tunnel:max_tunnel,
                                       term_idx]
                if smoothing:
                    smooth = savgol_filter(tunnel_values, tunnel_width_half, 3)
                    max_index = np.argmax(smooth)
                    
                    # test if neighboring values are higher and choose those instead
                    neighbors = tunnel_values[max_index-1:max_index+2]
                    if len(neighbors) > 0:
                        max_index += np.argmax(neighbors)-1
                        
                else:
                    max_index = np.argmax(tunnel_values)
                
                current_coil_idx = min(min_tunnel+max_index,
                                    coil_steps-1)
                max_ind[term_idx] = current_coil_idx
            
            # lower cpr
            current_coil_idx = coil_steps//2
            for term_idx in range(term_steps//2, -1, -1):
                min_tunnel = min(term_steps-2,max(0, current_coil_idx-tunnel_width_half))
                max_tunnel = max(1, min(coil_steps-1, current_coil_idx+tunnel_width_half))
                tunnel_values = I_crit[min_tunnel: max_tunnel,
                                       term_idx]
                if smoothing:
                    smooth = savgol_filter(tunnel_values, tunnel_width_half, 2)
                    max_index = np.argmax(smooth)
                    
                    # test if neighboring values are higher and choose those instead
                    neighbors = tunnel_values[max_index-1:max_index+2]
                    if len(neighbors) > 0:
                        max_index += np.argmax(neighbors)-1

                else:
                    max_index = np.argmax(tunnel_values)
                
                current_coil_idx = min(min_tunnel+max_index,
                                        coil_steps-1)
                max_ind[term_idx] = current_coil_idx
            
            
        case _:
            raise Exception("This algorithm for finding maxima in IcMatrix does not exist yet") 

    column_idcs = np.arange(I_coil.shape[1])
    coil_max = I_coil[max_ind,column_idcs]
    term_max = I_term[max_ind,column_idcs]
    ic_data_max = I_c_data[max_ind,column_idcs,:]
    # if term is reversed, reverse all
    if term_max[0] > term_max[-1]:
        coil_max = coil_max[::-1]
        term_max = term_max[::-1]
        ic_data_max = ic_data_max[::-1,:]
    
    
    if manual is None or manual[0] is None or manual[2] is None:
        # approximation of the volt_criterion
        volt_crit = np.mean(np.abs(ic_data_max[np.where(ic_data_max[:,1] == 1)[0], 4]))
        # rule out all points that are not eligible for CPR
        condition = np.logical_and(np.abs(ic_data_max[:,5]) > volt_crit/2,
                                    np.abs(ic_data_max[:,4]) > volt_crit/2)
        # except it is near the demarcation line
        condition[len(term_max)//7:-len(term_max)//7] = False
        
    # select the CPR regions
    types = np.zeros_like(coil_max)
    if manual is not None:
        bottom, demarcation, top = manual
        if demarcation is not None:
            demarcation = np.argmin(np.abs(term_max-demarcation))
        else:
            demarcation = np.argmin(coil_max)
        if top is not None:
            top = np.argmin(np.abs(term_max-top))
        else:
            top = np.where(condition == False)[0][-1]
        if bottom is not None:
            bottom = np.argmin(np.abs(term_max-bottom))
        else:
            bottom = np.where(condition == False)[0][0] 
            
        types[bottom:demarcation] = 1
        types[demarcation:top] = 2
    elif I_crit.shape[1] > 1:
            
        # TODO make this more general
        volt_crit = np.mean(np.abs(ic_data_max[np.where(ic_data_max[:,1] == 1)[0], 4]))
        # if V12 is resistive it is the CPR of JJ1
        types = np.where(np.abs(ic_data_max[:,5]) > volt_crit/2, 
                         1, types)
        # if V23 is resistive it is the CPR of JJ2
        types = np.where(np.abs(ic_data_max[:,4]) > volt_crit/2, 
                         2, types)
        # if both are resistive it is wrong
        condition = np.logical_and(np.abs(ic_data_max[:,5]) > volt_crit/2,
                                   np.abs(ic_data_max[:,4]) > volt_crit/2)
        # except it is near the demarcation line
        condition[len(types)//7:-len(types)//7] = False
        types = np.where(condition, 
                         0, types)
    
    return np.row_stack((types,coil_max, term_max, ic_data_max[:,0]))

def calculate_CPR(phi_max_data,
                  asymmetry_factors,
                  beta_L,
                  mod_width = 1,
                  coil_offset = .0,
                  ls = (1,1,1,1),
                  mus = (0,0),
                  I_0 = 1):
    
    """Get CPR of a 4-JJ SQUID

    Args:
        phi_max_data (np.array): [Phimax_status, I_coil, I_term, I_crit]
        asymmetry_factors (tuple): [a1, a2, a3]
        beta_L (float): in SI units
        mod_width (float, optional): in SI units. Defaults to 1.
        coil_offset (float, optional): in SI units. Defaults to .0.
        ls (tuple, optional): [l1, l2, l3, l4]. Defaults to (1,1,1,1).
        mus (tuple, optional): [mu_1, mu_2]. Defaults to (0,0).
        I_0 (float, optional): in SI units. Defaults to 1.
    """
    
    # lower CPR of junction 2
    lower_phimax_idxs = np.where(phi_max_data[0] == 1)
    upper_phimax_idxs = np.where(phi_max_data[0] == 2)
    
    i_coil = (phi_max_data[1,:]+coil_offset)/mod_width
    i_term = phi_max_data[2,:]/I_0
    i_crit = phi_max_data[3,:]/I_0
    
    a1, a2, a3 = asymmetry_factors
    # normalize ls
    ls_norm = np.array(ls)/np.sum(ls)
    l1, l2, l3, l4 = ls_norm
    mu_1, mu_2 = mus
    
    # CPR of junction 1 (upper one)
    phi_bias = beta_L/2 * ((l1+l2-l3-l4)/2 * i_crit[upper_phimax_idxs] \
                            + (3*l2-l1-l3-l4)/4 * i_term[upper_phimax_idxs])
    
    delta_1 = -2 * np.pi*(i_coil[upper_phimax_idxs] + phi_bias)\
              + np.pi*beta_L* i_term[upper_phimax_idxs]/4 + mu_1
    
    F1_a1_I0 = -i_term[upper_phimax_idxs]/a1 + a2/a1
    
    # CPR of junction 2 (lower one)
    phi_bias = beta_L/2 * ((l1+l2-l3-l4)/2 * i_crit[lower_phimax_idxs] \
                            + (3*l2-l1-l3-l4)/4 * i_term[lower_phimax_idxs])
    
    delta_2 = -2*np.pi*(i_coil[lower_phimax_idxs] + phi_bias)\
               - np.pi*beta_L* i_term[lower_phimax_idxs]/4 + mu_2
    
    F2_a2_I0 = i_term[lower_phimax_idxs]/a2 + a1/a2
    
    return np.row_stack((delta_1, F1_a1_I0)), np.row_stack((delta_2, F2_a2_I0))

def load_CPR(filepath, **kwargs):
    data = np.loadtxt(filepath, **kwargs).T
    
    idxs_1 = np.where(np.invert(np.isnan(data[0])))[0]
    idxs_2 = np.where(np.invert(np.isnan(data[2])))[0]
    
    CPR_up = data[:2, idxs_1]
    CPR_low = data[2:, idxs_2]
    
    return CPR_up, CPR_low

def save_CPR(filepath, CPR_data, **kwargs):
    CPR_up_len = CPR_data[0].shape[1]
    CPR_low_len = CPR_data[1].shape[1]
    
    output = np.full((max(CPR_low_len, CPR_up_len), 4), np.nan)
    output[:CPR_up_len,:2] = CPR_data[0].T
    output[:CPR_low_len,2:] = CPR_data[1].T
    
    np.savetxt(filepath, output, **kwargs,
               header="delta_1 F1_a1_I delta_2 F2_a2_I",
               comments="#")
    
def get_modulation_peaks(x, y,
                  smooth_data=True,
                  start_peak = 5,
                  end_peak = 5,
                  plot_diagram=False,
                  find_peak_params=dict(),#{'distance': 50, 'prominence': 5e-6},
                  filter_params={'window_length': 51, 'polyorder': 3},):
    """Get peaks or minimas of the current

    Args:
        x (_type_): _description_
        y (_type_): _description_
        smooth_data (bool, optional): _description_. Defaults to True.
        start_peak (int, optional): _description_. Defaults to 5.
        end_peak (int, optional): _description_. Defaults to 5.
        plot_diagram (bool, optional): _description_. Defaults to False.
        find_peak_params (_type_, optional): _description_. Defaults to dict().
        filter_params (dict, optional): _description_. Defaults to {'window_length': 51, 'polyorder': 3}.

    Returns:
        _type_: _description_
    """
    
    if smooth_data:
        y_smooth = savgol_filter(y, **filter_params)
    else:
        y_smooth = y

    peaks, _ = find_peaks(y_smooth, **find_peak_params)
    
    # remove start and end point, because the will most definitely not be real maxima
    peaks = [peak for peak in peaks if peak >= start_peak or peak <= len(y_smooth)-end_peak-1]
    if len(peaks) < 2:
        # search for minima
        peaks, _ = find_peaks(-y_smooth, **find_peak_params)
        peaks = [peak for peak in peaks if peak >= start_peak or peak <= len(y_smooth)-end_peak-1]
        
    peak_x = x[peaks]
        
    if plot_diagram:
        if smooth_data:
            plt.plot(x,y)
        plt.plot(x,y_smooth)
        for peak in peaks:
            print(peak, x[peak])
            plt.axvline(x[peak], linestyle="--")
        plt.ylabel(r"y")
        plt.xlabel(r"x")
        plt.show()

    return peaks, peak_x

def get_mod_width(x, y, **modulation_peak_kwargs):
    _, peak_x = get_modulation_peaks(x, y, **modulation_peak_kwargs)
    return np.mean(np.diff(peak_x))

def get_coil_offset(pos_data_0, neg_data_0):
    raise NotImplementedError("This function is not implemented yet")
    
def plot_CPR(delta, F, 
             fmt="x",
             ax=None,
             show=False, close=True, tight_layout=False, save_loc=None, grid=False,
             transform_axis=(0, 0, 1, 1),
             xlabel=r"$\delta$",
             ylabel=r"$F_i / (a_i I_0)$",
            **plot_kwargs):
    if ax is None:
        _, ax = plt.subplots()
        
    ax.plot(delta, F, fmt, **plot_kwargs)
    
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    
    plot_env(show=show, close=close, tight_layout=tight_layout, save_loc=save_loc, ax=ax, transform_axis=transform_axis, grid=grid)
    
    return ax

def plot_CPR_fit(fit_params, CPR_data, 
                 fit_func = None, 
                 ax=None,
                 label=None,
                 show=False, close=True, tight_layout=False, save_loc=None, grid=True,
                transform_axis=(0, 0, 1, 1),
                **plot_kwargs):
    
    if ax is None:
        _, ax = plt.subplots()
        
    start = np.min(CPR_data[0])
    end = np.max(CPR_data[0])
    boundary = 0.5*(np.max(CPR_data[0]) - np.min(CPR_data[0]))
    delta = np.linspace(start-boundary, end+boundary, 1000)
    
    if fit_func is None:
        CPR_fit_func = CPR_fit_function()
    else:
        CPR_fit_func = fit_func
    
    F = CPR_fit_func(delta, *fit_params)
    if label is None:
        label = print_name_value_unit(r'\ell', 'bridge', fit_params[1], round_digits=2)\
                + "\n" + print_name_value_unit(r'\mu',value=fit_params[0], round_digits=2)
        if len(fit_params) > 2:
            label += r"\\" +  print_name_value_unit(r'A', value=fit_params[2], round_digits=2)
    
    ax.plot(delta, F,
             label=label,
             **plot_kwargs)
    ax.legend(loc="upper left")
    
    plot_env(show=show, close=close, 
             tight_layout=tight_layout, 
             save_loc=save_loc, 
             ax=ax, 
             transform_axis=transform_axis, 
             grid=grid)

    return ax

def fit_CPR(delta, F, fit_func=None, 
            p0=[0.2,0.2], 
            bounds=([-np.pi,-2], [np.pi, 2]),
            **fit_kwargs):
    
    if fit_func is None:
        CPR_fit_func = CPR_fit_function()
    else:
        CPR_fit_func = fit_func
    
    popt, pcov = curve_fit(CPR_fit_func, delta, F, p0=p0,
                           bounds=bounds, **fit_kwargs)
    return popt, pcov

def CPR_fit_function(N=900):
    return lambda delta, mu, l_bridge: CPR_recursive(delta, mu, l_bridge, A=1, N=N)

def CPR_fit_function_with_amplitude(N=100):
    return lambda delta, mu, l_bridge, A: CPR_recursive(delta, mu, l_bridge, A=A, N=N)

def CPR_recursive(delta, mu, l_bridge, A=1, N=10):
    if N == 0:
        return delta-mu
    else:
        return A*np.sin(delta-mu-l_bridge*CPR_recursive(delta=delta, 
                                                      mu=mu, 
                                                      l_bridge=l_bridge, 
                                                      A=A, 
                                                      N=N-1))

def asymmetry_factors_IcMatrix(data, manual=None, I_0=None, mod_width=None, verbose=True):
    """
    extract asymmetry factors
    vertical extension below demarcation line=2*a_2 
    vertical extension above demarcation line=2*a_1
    demarcation line at a_2 - a_1
    for every point below demarcation line ic = a_1 + a_3 
    for every point above demarcation line ic = a_2 + a_3 - i_2 
    
    Parameters
    ----------
    data: from load_PhiMax()
    manual: None/Tuple(num, num, num)
        indices of the edges and demarcation line in phimax
    I_0: float
        I_0 in units of data
    mod_width: None/num
        to normalize by modwidth
    tests: bool
        whether to print a lot of tests and stats about asymmetry parameters
    """

    data = data.copy()
    # normalize
    if I_0 is not None:
        data[2:4] = data[2:4]/I_0
    
    if mod_width is not None:
        data[1] = data[1]/mod_width

    if manual is None:
        types = data[0]
    else:
        types = np.zeros_like(data[0])
        bottom, demarcation, top = manual
        types[bottom:demarcation] = 1
        types[demarcation:top] = 2

    upper_Phimax = data[:,types==2]
    lower_Phimax = data[:,types==1]
    # a1/a2 from vertical extension of phi-max
    a1_extend = 0.5*np.abs(np.max(upper_Phimax[2]) - np.min(upper_Phimax[2]))
    a2_extend = 0.5*np.abs(np.max(lower_Phimax[2]) - np.min(lower_Phimax[2]))
    # a1/a2 from midpoints of phi-max
    a1_midpoint = 0.5*np.abs(np.max(lower_Phimax[2]) + np.min(lower_Phimax[2]))
    a2_midpoint = 0.5*np.abs(np.max(upper_Phimax[2]) + np.min(upper_Phimax[2]))

    a1 = (a1_extend + a1_midpoint)*0.5 
    a2 = (a2_extend + a2_midpoint)*0.5 
    # a1 = a1_extend
    # a2 = a2_extend
    
    # a3 
    a3_up = upper_Phimax[3]-a2+upper_Phimax[2]
    a3_low = lower_Phimax[3]-a1
    
    a3 = np.mean(np.concatenate((a3_up, a3_low)))

    # test if a1 and a2 and 3 are sensible
    if verbose:
        print("demarcation line comparison"
              f"\nextend a2-a1 = {a2_extend-a1_extend} "
              f"\nmidpoints a2-a1 = {a2_midpoint-a1_midpoint} "
              f"\ndata midpoint {(np.max(lower_Phimax[2]) + np.min(upper_Phimax[2]))/2}")
        print()
        print(f"min(a1,a2)+a3 = {min(a1,a2)+a3}")
        #test horizontal extend
        print("horizontal extend", np.max(lower_Phimax[1]) - np.min(lower_Phimax[1]))
        print()
        print(f"a1 = {a1:.4e} a2 = {a2:.4e} a3 = {a3:.4e}")
    return a1, a2, a3

def plot_IcIterm(I_coil, I_coils_form, I_terms_form, I_crits_form, 
                 coil_factor=1,
                 term_factor=1,
                 crit_factor=1,
                 units=(1,1,1),
                 ax=None, 
                 figsize=(6,5), 
                 show=False, close=True, tight_layout=False, save_loc=None,
                 transform_axis=(-0.025,0, 0.9, 0.9),
                 **plot_params):
    """
    plot Ic(I_term) for several or one I_coil
    
    Parameters
    ----------
    I_coil: float / list / np.array
        list or single value of the I_coils at which curves should be plotted
    I_coil_form: np.array
        I_coils as created from format_IcMatrix()
    I_term_form: np.array
        I_terms as created from format_IcMatrix()
    I_crit_form: np.array
        I_crits as created from format_IcMatrix()
    ax: plt.axis()
        ax that is returned by plt.subplots() to enable multiple plots of IcH
    figsize: tuple(float, float)
        size of plt.figure()
    coil_factor: double
        calculate B-field from coil current
    term_factor: double
        normalization of I_term
    crit_factor: double
        normalization of I_crit
    **plot_params
        other options for plotting.plot_env()
    show: bool
        whether to show the figure at the beginning
    close: bool
        whether to close the figure at the and
    tight_layout: bool
        whether to use plt.tight_layout or not, can not be used together with scale_axis
    save_loc: str, pathlib.Path, None
        location where to save the diagram. If None, nothing is saved
    transform_axis: tuple (x_shift, y_shift, x_scale, y_scale)
        Tuple that contains  x_shift, y_shift, x_scale, y_scale to transform axis
    """
    I_crits_form = I_crits_form[:,:,0]
    
    if ax is None:
        _, ax = plt.subplots(figsize=figsize)
    if isinstance(I_coil, (list, np.ndarray)):

        for I_co in I_coil:
        #find closest index to given value
            index = int(np.round(np.mean(np.argmin(np.abs(I_coils_form - I_co), axis=0))))
            label = rf" ${np.mean(I_coils_form[index,:])*coil_factor/units[0]:.2f}$"
                    
            ax.plot(I_terms_form[index,:]*term_factor/units[1], 
                    I_crits_form[index,:]*crit_factor/units[2], 
                    label=label, 
                    **plot_params)

        if coil_factor != 1:
            ax.legend(title=print_name_value_unit(r"$B$", unit=num_2_si_factor(units[0])+r"\tesla"),
                      loc='center left', 
                      bbox_to_anchor=(1, 0.5), 
                      fancybox=False)
        else:
            ax.legend(title=r"$I_{\text{coil}}$ " + print_unit(num_2_si_factor(units[0])+r"\ampere"),
                      loc='center left', 
                      bbox_to_anchor=(1, 0.5), 
                      fancybox=False)
        ax.set_title(r"$I_{\text{crit}}(I_{\text{term}})$")
    
    elif isinstance(I_coil, (type(None), tuple)):
        if I_coil is None:
            start, end = 0, None
        else:
            start = np.argmin(np.abs(I_coils_form[:,0] - I_coil[0]))
            end = np.argmin(np.abs(I_coils_form[:,0] - I_coil[1]))
            if start > end:
                start, end = end, start

        
        ax.plot(I_terms_form[:, start:end].T*term_factor/units[1], 
                I_crits_form[:, start:end].T*crit_factor/units[2], 
                **plot_params)
        # ax.set_title(r"$I_{\text{crit}}(I_{\text{term}})$"+ f"({I_coils_form[start, 0]:.1f};{I_coils_form[end, 0]:.1f})")
    
    else:
        # find closest index to given value
        index = int(np.round(np.mean(np.argmin(np.abs(I_coils_form - I_coil), axis=0))))

        ax.set_title(r"$I_{\text{crit}}(I_{\text{term}})$ @ $I_{\text{coil}} = " +
                rf"{np.mean(I_coils_form[index,:])*coil_factor/units[0]:.2f}\,$" + 
                print_unit(num_2_si_factor(units[0])+r"\ampere", add_brackets=False))
        ax.plot(I_terms_form[index,:]*term_factor/units[1], 
                I_crits_form[index,:]*crit_factor/units[2], 
                **plot_params)

    if term_factor != 1:
        ax.set_xlabel(r"$i_{\text{term}}$")
    else:
        ax.set_xlabel(r"$I_{\text{term}}$ " + print_unit(num_2_si_factor(units[1])+r"\ampere"))
    if crit_factor != 1:
        ax.set_ylabel(r"$i_{\text{crit}}$")
    else:
        ax.set_ylabel(r"$I_{\text{crit}}$ " + print_unit(num_2_si_factor(units[2])+r"\ampere"))
    ax.grid(which='major', alpha=0.5)
    ax.grid(which='minor', alpha=0.1)
    plot_env(show=show, 
        close=close, 
        tight_layout=tight_layout, 
        save_loc=save_loc, 
        ax=ax, 
        transform_axis=transform_axis)

    return ax

def IcIcoil_from_IcMatrix(I_term, 
                          I_coils_form, I_terms_form, I_crits_form,
                          coil_factor=1,
                          term_factor=1,
                          crit_factor=1,
                          sort=True
                        ):
    """This searches for Ic(I_coil) for different terminal currents in IcMatrix

    Args:
        I_term (float or list or np.ndarray, optional): Terminal current(s) for which to find Ic(I_coil). If None, all terminal currents will be used. Defaults to None.
        I_coils_form (np.ndarray): Array of coil currents corresponding to the IcMatrix.
        I_terms_form (np.ndarray): Array of terminal currents corresponding to the IcMatrix.
        I_crits_form (np.ndarray): Array of critical currents corresponding to the IcMatrix.
        coil_factor (int, optional): Scaling factor for coil currents. Defaults to 1.
        term_factor (int, optional): Scaling factor for terminal currents. Defaults to 1.
        crit_factor (int, optional): Scaling factor for critical currents. Defaults to 1.

    Returns:
        tuple[np.ndarray, np.ndarray, np.ndarray]: Tuple containing the coil currents, terminal currents, and critical currents for the specified terminal current(s).
    """    
    if isinstance(I_term, (list, np.ndarray)):
        idxs = []
        for I_t in I_term:
            index = int(np.round(np.mean(np.argmin(np.abs(I_terms_form - I_t), axis=1)))) 
            idxs.append(index)
            
        idxs = np.sort(idxs)
        if sort and len(idxs) > 1 and I_terms_form[0, idxs[0]] > I_terms_form[0, idxs[-1]]:
            idxs = idxs[::-1]
        return I_coils_form[:,idxs]*coil_factor, I_terms_form[:,idxs]*term_factor, I_crits_form[:,idxs,:]*crit_factor,
    
    elif I_term is None:
       return I_coils_form*coil_factor, I_terms_form*term_factor, I_crits_form[:,:,0]*crit_factor 
        
    else:
        index = int(np.round(np.mean(np.argmin(np.abs(I_terms_form - I_term), axis=1)))) 

        return I_coils_form[:,index].reshape(-1,1)*coil_factor, I_terms_form[:,index].reshape(-1,1)*crit_factor, I_crits_form[:,index, :].reshape(-1,1,I_crits_form.shape[2])*coil_factor

def save_IcIcoil(file_path, I_coil, I_term, I_crit, 
                 coil_factor=1,
                 term_factor=1,
                 crit_factor=1,):
    """save IcMatrix as Ic(I_coil) for every I_term in one file. 
        Use IcIcoil_from_IcMatrix to get just some terminal currents

    Args:
        file_path (str): The file path to save the Ic(I_coil) data.
        I_coil (np.ndarray): IcMatrix coil current data.
        I_term (np.ndarray): IcMatrix terminal current data.
        I_crit (np.ndarray): IcMatrix critical current data.
        coil_factor (int, optional): The scaling factor for coil currents. Defaults to 1.
        term_factor (int, optional): The scaling factor for terminal currents. Defaults to 1.
        crit_factor (int, optional): The scaling factor for critical currents. Defaults to 1.
    """
    np.savetxt(file_path, np.column_stack((I_coil[:,0]*coil_factor, 
                                           I_crit[:,:,0]*crit_factor)), 
               header=r"I_coil\I_term "\
                   + " ".join(f"{i:.18e}" for i in np.mean(I_term*term_factor, axis=0))\
                   + "\n",
               comments="#")
    
def save_IcIcoils(ic_matrix_path,
                coil_factor=1,
                term_factor=1,
                crit_factor=1,
                delete=True):
    """Does the same as save_IcIcoil but saves Ic(I_coil) for every I_term separately

    Args:
        ic_matrix_path (str): The path to the IC matrix file.
        coil_factor (float, optional): A scaling factor for I_coil values. Defaults to 1.
        term_factor (float, optional): A scaling factor for I_term values. Defaults to 1.
        crit_factor (float, optional): A scaling factor for I_crit values. Defaults to 1.

    Returns:
        None
    """
    ic_matrix_path = Path(ic_matrix_path)
    I_coil, I_term, I_crit = format_IcMatrix(load_IcMatrix(ic_matrix_path))
    save_path = ic_matrix_path.parent/f"IcH_{ic_matrix_path.stem}"
    save_path.mkdir(exist_ok=True)
    # empty save_path directory
    if delete:
        for file in save_path.glob("IcH*.dat"):
            file.unlink()
    
    for i in range(I_term.shape[1]):
        np.savetxt(save_path/f"IcH_T2_{np.mean(I_term[:,i]*term_factor*1e6):.4f}_uA.dat", 
                   np.column_stack((I_coil[:,i]*coil_factor, 
                                    I_crit[:,i]*crit_factor)), 
                #    header=r"I_coil I_crit", # headers dont work with GoldExi
                #    comments="#",
                   )
        
def save_IcIterms(ic_matrix_path,
                  coil_factor=1,
                  term_factor=1,
                  crit_factor=1,
                  delete=True):
    """Does the same as save_IcIcoil but saves the Ic(I_term) for every I_coil seperately"""
    
    ic_matrix_path = Path(ic_matrix_path)
    I_coil, I_term, I_crit = format_IcMatrix(load_IcMatrix(ic_matrix_path))
    save_path = ic_matrix_path.parent/f"IcT2_{ic_matrix_path.stem}"
    save_path.mkdir(exist_ok=True)
    # empty save_path directory
    if delete:
        for file in save_path.glob("IcH*.dat"):
            file.unlink()
    
    for i in range(I_coil.shape[0]):
        np.savetxt(save_path/f"IcT2_C2_{np.mean(I_coil[i,:]*coil_factor*1e3):.4f}_mA.dat", 
                   np.column_stack((I_term[i,:]*term_factor, 
                                    I_crit[i,:]*crit_factor)), 
                #    header=r"I_term I_crit", # headers dont work with GoldExi
                #    comments="#",
                   )
    

def plot_IcIcoil(I_term, I_coils_form, I_terms_form, I_crits_form, 
                 coil_factor=1,
                 second_coil_factor=None,
                 term_factor=1,
                 crit_factor=1, 
                 calculate_errors=False,
                 coil_offset=.0,
                 units = (1,1,1),
                 ax=None,
                 figsize=(8,5),
                 legend_suffix="",
                 title=r"$I_{\text{crit}}(H)$ @ ",
                 show=False, 
                 close=True, 
                 tight_layout=False, 
                 reverse_order=False,
                 round_precision=2,
                 save_loc=None,
                 transform_axis=(-0.025,0, 0.9, 0.95),
                 **plot_params):
    """
    plot Ic(I_term) for several or one I_coil
    
    Parameters
    ----------
    I_coil: float / list / np.array
        list or single value of the I_coils at which curves should be plotted
    I_coil_form: np.array
        I_coils as created from format_IcMatrix()
    I_term_form: np.array
        I_terms as created from format_IcMatrix()
    I_crit_form: np.array
        I_crits as created from format_IcMatrix()
    coil_factor: None/float
        factor that describes the relation between coil current and magnetic field
        in Tesla/Ampere 
    second_coil_factor: None/float
        factor for phi_0 axis at top, usually 1/mod_width
    crit_factor: None/float
        multiplier of critical current form normalization
    term_factor: double
        normalization of I_term
    crit_factor: double
        normalization of I_crit
    coil_offset: double
        offset for coil current in unit of coil_current
    ax: plt.axis()
        ax that is returned by plt.subplots() to enable multiple plots of IcH
    figsize: tuple(float, float)
        size of plt.figure()
    title: str
        title of the plot
    **plot_params
        other options for plt.plot()
    show: bool
        whether to show the figure at the beginning
    close: bool
        whether to close the figure at the and
    tight_layout: bool
        whether to use plt.tight_layout or not, can not be used together with scale_axis
    save_loc: str, pathlib.Path, None
        location where to save the diagram. If None, nothing is saved
    transform_axis: tuple (x_shift, y_shift, x_scale, y_scale)
        Tuple that contains  x_shift, y_shift, x_scale, y_scale to transform axis
    """
    I_crits_form = I_crits_form[:,:,0]
    
    if ax is None:
        _, ax = plt.subplots(figsize=figsize)
    
    # find correct files for given I_terms
    if isinstance(I_term, (list, np.ndarray)):
        
        for I_t in I_term:
            index = int(np.round(np.mean(np.argmin(np.abs(I_terms_form - I_t), axis=1)))) 
            
            if calculate_errors:
                label = rf"$({np.mean(I_terms_form[:,index])*term_factor/units[1]:.2f} \pm {np.std(I_terms_form[:,index])*term_factor/units[1]:.2f})\,${legend_suffix}"
            else:
                label = rf"\num[round-mode=places, round-precision={round_precision}]{{{np.mean(I_terms_form[:,index])*term_factor/units[1]}}}{legend_suffix}"
            
            ax.plot((I_coils_form[:,index]+coil_offset)*coil_factor/units[0], 
                    I_crits_form[:,index]*crit_factor/units[2], 
                    label=label, **plot_params)

        if term_factor != 1:
            leg = ax.legend(title=r"$i_{\text{term}}$ ", 
                            loc='center left', 
                            bbox_to_anchor=(1, 0.5), 
                            fancybox=False)
        else:
            leg = ax.legend(title=r"$I_{\text{term}}$ " + print_unit(num_2_si_factor(units[1])+r"\ampere"), 
                            loc='center left', 
                            bbox_to_anchor=(1, 0.5), 
                            fancybox=False)

        for label in leg.texts:
            text = label.get_text()
            if not "{-" in text:
                text = "+"+text
            label.set_text(tex_(text))
            label.set_position((0,3))

        if not (title == ""):
            ax.set_title(title[:-3], pad=15)
    
    elif I_term is None:
        if reverse_order:
            ax.plot((I_coils_form[:,::-1]+coil_offset)*coil_factor/units[0], 
                I_crits_form[:,::-1]*crit_factor/units[2], 
                **plot_params)
        else:
            ax.plot((I_coils_form+coil_offset)*coil_factor/units[0], 
                I_crits_form*crit_factor/units[2], 
                **plot_params)
        
        if not (title == ""):
            ax.set_title(title + f" {np.min(I_terms_form)/units[1]:.1f} $\leq I_{{term}}  \leq$ {np.max(I_terms_form)/units[1]:.1f}", pad=15)
           
    else:
        index = int(np.round(np.mean(np.argmin(np.abs(I_terms_form - I_term), axis=1)))) 

        if calculate_errors:
            label = (r"$I_{\text{term}} = " + 
                rf"({np.mean(I_terms_form[:,index])*term_factor/units[1]:.2f} \pm {np.std(I_terms_form[:,index])*term_factor/units[1]:.2f})\,$" + 
                print_unit(num_2_si_factor(units[1])+r"\ampere", add_brackets=False)) + legend_suffix
        else:
            label = (r"$I_{\text{term}} = " + 
                rf"{np.mean(I_terms_form[:,index])*term_factor/units[1]:.2f} \,$" + 
                print_unit(num_2_si_factor(units[1])+r"\ampere", add_brackets=False)) + legend_suffix
    
        ax.plot((I_coils_form[:,index]+coil_offset)*coil_factor/units[0], 
                I_crits_form[:,index]*crit_factor/units[2], **plot_params)

        if not (title == ""):
            ax.set_title(title + label, pad=15)



    if coil_factor != 1:
        ax.set_xlabel(r"$B$"+print_unit(num_2_si_factor(units[0])+r"\tesla"))
    else:
        ax.set_xlabel(r"$I_{\text{coil}}$ " + print_unit(num_2_si_factor(units[0])+r"\ampere"))
    if second_coil_factor is not None:
        f = lambda x: x/coil_factor*second_coil_factor*units[0]
        g = lambda x: x/coil_factor/second_coil_factor*units[0]
        ax2 = ax.secondary_xaxis("top", functions=(f,g), zorder=1)
        ax2.set_xlabel(print_name_value_unit("\phi", "a", unit="\Phizero"), va='bottom')
        ax.tick_params(top=False, which='both')
        ax2.tick_params(axis="x", direction='in', which='both')
    if crit_factor != 1:
        ax.set_ylabel(r"$i_{\text{crit}}$")
    else:
        ax.set_ylabel(r"$I_{\text{crit}}$ " + print_unit(num_2_si_factor(units[2])+r"\ampere"))

    ax.grid(which='major', alpha=0.5)
    ax.grid(which='minor', alpha=0.1)
    plot_env(show=show, 
            close=close, 
            tight_layout=tight_layout, 
            save_loc=save_loc, 
            ax=ax, 
            transform_axis=transform_axis)

    return ax

def plot_IV(filepath, 
            ax=None, 
            interval=slice(0,None),
            figsize=(4.2,3.15), 
            which_lines=slice(0, None),
            units=(1e-3, 1e-6),
            label=["$V_{13}$", "$V_{23}$", "$V_{12}$"],
            invert_plotting_order=True,
            offset_location=None,
            offset=None,
            legend=True,
            xlim=None,
            ylim=None,
            show=False, close=True, tight_layout=False, save_loc=None,
            transform_axis=(0,0,1,1),
            **plot_kwargs):
    """
    plot Terra3_IV from filepath

    Parameters:
    -------------
    file_path: pathlib.Path/ str
        string to file being plotted
    interval: slice
        which part of IV should be plotted
    labels: list(str)
        labels of 3 lines
    invert_plotting_order: bool
        invert plotting order without changing the order in legend
    legend: bool
        show legend
    **plot_params
        other options for plt.plot()
    show: bool
        whether to show the figure at the beginning
    close: bool
        whether to close the figure at the and
    tight_layout: bool
        whether to use plt.tight_layout or not, can not be used together with scale_axis
    save_loc: str, pathlib.Path, None
        location where to save the diagram. If None, nothing is saved
    transform_axis: tuple (x_shift, y_shift, x_scale, y_scale)
        Tuple that contains  x_shift, y_shift, x_scale, y_scale to transform axis
    """

    filepath = Path(filepath)
    if ax is None:
        _, ax = plt.subplots(figsize=figsize)
    if isinstance(which_lines, int):
        which_lines = [which_lines]
    
    # load data
    data = np.genfromtxt(filepath, delimiter="\t")

    # load files_generated and offset.txt to apply offsets
    # find_index of files_generated to then extract correct offset
    if offset is not None:
        offset = offset
    else:
        offset = 0        
    
    if offset_location is not None:
        files_generated = np.genfromtxt(filepath.parent.parent/"files_generated.txt", dtype=str)
        file_index = np.where(files_generated == filepath.name)
        offsets = np.genfromtxt(offset_location, delimiter="\t")
        offset = offsets[file_index].flatten()  
    I = data[interval,0] * 1e-6 / units[1]
    # subtract offset
    Vs = data[interval,1:] - np.nan_to_num(offset)
    
    Vs = Vs[:,which_lines] * 1e-3 / units[0]

    if Vs.shape[1]>1:
        label = np.array(label)[which_lines]

        # plotting

        for line in range(Vs.shape[1]):
            V = Vs[:,line]
            ax.plot(V, I, **plot_kwargs, label=label[line])
    else:
        ax.plot(Vs, I, **plot_kwargs, label=label)
    
    if invert_plotting_order:
        lines = ax.get_lines()
        for i, line in enumerate(lines, -len(lines)):
            line.set_zorder(abs(i))

    plt.grid(which='major', alpha=0.5)
    plt.grid(which='minor', alpha=0.1)
    if legend:
        ax.legend()
    ax.set_xlabel(print_name_value_unit("V", unit=num_2_si_factor(units[0])+r"\volt"))
    ax.set_ylabel(print_name_value_unit("I", "bias", unit=num_2_si_factor(units[1])+r"\ampere"))
    
    if xlim is not None:
        ax.set_xlim(xlim)
    if ylim is not None:
        ax.set_ylim(ylim)

    plot_env(show=show, 
        close=close, 
        tight_layout=tight_layout, 
        save_loc=save_loc, 
        ax=ax, 
        transform_axis=transform_axis)
    
    return ax

def load_files_generated(main_dir, files_generated="files_generated.txt"):
    """
    load data from files_generated file and order it in a x b matrix

    Parameters:
    -----------
    main_dir: pathlib.Path/str
        main_dir 
    files_generated: str
        name of files_generated file
    """
    
    regex = get_IV_regex()
    numbers = np.fromregex(main_dir/files_generated, regex, [('coil_idx',float),('term_idx',float),
                                                             ('coil', float),('term', float)])
    float_view = numbers.view((float, len(numbers.dtype.names)))
    
    # could also just use np.max(float_view[:,0]) and np.max(float_view[:,1
    n_i_coil = len(np.unique(float_view[:,0]))
    n_i_term = len(np.unique(float_view[:,1]))
    
    output = np.zeros((n_i_coil* n_i_term, 2))
    output[:len(float_view),0] = float_view[:,2]
    output[:len(float_view),1] = float_view[:,3]
    
    output = output.reshape((n_i_coil, n_i_term,-1))
    
    # replace last row coils and terms with known ones
    output[-1,:,0] = output[-1,0,0]
    if n_i_coil%2 == 1:
        output[-1,:,1] = output[0,:,1]
    else:
        output[-1,:,1] = output[1,:,1]

    return output

@cache
def get_IV_regex():
    """
    get regex for IV files
    """
    return re.compile("(\d+)_(\d+)_IV_with_coil_(.*)uA_term_(.*)uA")

def extract_IV_name_data(file_name:str):
    """
    extract data from file name

    Parameters:
    -----------
    file_name: str
        file name
    """
    regex = get_IV_regex()
    groups = regex.match(file_name).groups()
    return int(groups[0]), int(groups[1]), float(groups[2]), float(groups[3])
    

def plot_max_IVs(data, main_dir:str|Path, 
                 files_generated:str="files_generated.txt", 
                 start:int=0, 
                 save:str|Path=None,
                 offsets = 0,
                 video_dir:str|Path=None,
                 show:bool=True, close:bool=True, **plot_kwargs):
    """
    plot_max_IVs
        plot all Ivs on the phi max curve

    data
        data from load_PhiMax
    main_dir: str
        file location of files_generated.
    files_generated: str
        name of files_generated file
    start: int
        index to start at
    save: None/pathlib.Path/str
        storage location for output
    **plot_params
        other options for plotting.plot_env()
    show: bool
        whether to show the figure at the beginning
    close: bool
        whether to close the figure at the and
    """

    main_dir = Path(main_dir)
        
    data_loc = main_dir/"data"
    IVs = load_files_generated(main_dir, files_generated=files_generated)
    I_coils = data[1, start:]
    I_terms = data[2, start:]

    def update(frame, ax, save=None, show=True, close=True):
        ax.clear()
        
        
        I_coil = I_coils[frame] * 1e6
        I_term = I_terms[frame] * 1e6
        coil_index = np.argmin(np.abs(IVs[:,0,0] - I_coil))
        term_index = np.argmin(np.abs(IVs[coil_index,:,1] - I_term))
        I_term_real = IVs[coil_index, term_index, 1]
        # calculate leading indexes
        index_coil = coil_index + 1
        if index_coil % 2 == 0:
            index_term = IVs.shape[1] - term_index
        else:
            index_term = term_index + 1
        index_coil = f"{index_coil:0{int(np.log10(IVs.shape[0]))+1}}"    
        index_term = f"{index_term:0{int(np.log10(IVs.shape[1]))+1}}"
        # find by index 
        file_list = [file for file in os.listdir(data_loc) if file.startswith(f"{index_coil}_{index_term}")]
        if file_list:
            file_name = file_list[0] # there should only be one file
            print(file_name)
        else:
            # the old method of also including the numbers
            # basically deprecated
            I_coil_string = str(round(I_coil, 4)).rstrip('0')
            if abs(I_term) < 1:
                I_term_string = str(round(I_term_real, 5)).rstrip('0')
            else:
                I_term_string = str(round(I_term_real, 4)).rstrip('0')
            print(frame,": ",index_coil, index_term, I_coil_string, I_term_string)
            file_name = f"{index_coil}_{index_term}_IV_with_coil_{I_coil_string}uA_term_{I_term_string}uA"
        
        #plotting
        title = f"Coil={I_coil:.1f}uA, Term={I_term_real:.1f}uA"
        ax.set_title(title)
        if save is not None:
            plot_IV(data_loc / file_name, 
                    ax=ax, 
                    close=False,
                    show=False,
                    offset_location=offsets,
                    **plot_kwargs)  
            save_path = Path(save)
            save_path.mkdir(parents=True, exist_ok=True)
            plt.savefig(save_path / f"{file_name}.png")
            if show:
                plt.show()
            if close:
                plt.close()
        else:
            # if save is none, the function already handles everything
            plot_IV(data_loc / file_name, 
                    ax=ax, 
                    close=close, 
                    offset_location=offsets,
                    show=show, 
                    **plot_kwargs)  
        

    if video_dir is None:
        for i in range(len(I_coils)):
            fig, ax = plt.subplots()
            update(i, ax, save=save, show=show, close=close)
    else:
        from matplotlib.animation import FuncAnimation, FFMpegWriter
        fig, ax = plt.subplots()
        anim = FuncAnimation(fig, update, fargs=(ax, None, False, False), frames=len(I_coils), repeat=False)
        video_path = main_dir/video_dir
        video_path.mkdir(parents=True, exist_ok=True)
        FFwriter = FFMpegWriter(fps=10)
        anim.save(video_path/"IVs_Phimax.mp4", writer=FFwriter)
        plt.close()

def generate_IcMatrix(main_dir, 
                      files_generated_file="files_generated.txt", 
                      volt_criterion=5e-6, 
                      offsets=0,
                      volt_indices=[1,2,3],
                      negative=True,
                      progressbar=True,
                      append=False,
                      return_name_instead_of_data=True,
                      offset_method=("derivative=0", 9e-7, 0.1)):
    """Generate IcMatrix.

    Args:
        main_dir (str): The main directory of the Terra3 measurement.
        files_generated_file (str, optional): The name of the file containing the list of generated files. Defaults to "files_generated.txt".
        volt_criterion (float, optional): The voltage criterion for determining the critical current. Defaults to 5e-6 V.
        offsets (float or int or str or Path, optional): The offset value(s) to be applied to the data. Defaults to 0.
        volt_indices (int, optional): The index of the voltage column in the data. Defaults to 1.
        negative (bool, optional): Whether to also extract negative critical currents. Defaults to True.
        progressbar (bool, optional): Whether to display a progress bar. Defaults to True.
        append (bool, optional): Whether to append the generated IcMatrix to existing data. Defaults to False.
        offset_method (tuple, optional): The method and parameters for calculating the offset. Defaults to ("derivative=0", 5e-7, 0.1).

    Raises:
        ValueError: If volt_indices is 0.

    Returns:
        np.ndarray: The generated IcMatrix data.
    """
    
    
    if 0 in volt_indices:
        raise ValueError("volt_indices must be 1 or higher, because 0 is reserved for current index")
    
    main_dir = Path(main_dir)
    data_dir = main_dir/"data"
    # load files_generated as list of strings
    files_generated = np.loadtxt(main_dir/files_generated_file, dtype=str)
    num_files = len(files_generated)
    file_data = load_files_generated(main_dir, files_generated_file)
    save_dir = main_dir/"analysis"/Path(files_generated_file).stem
    save_dir.mkdir(parents=True, exist_ok=True)
    
    # get offset
    offsets_table = False
    offset_string = "_offs"
    if type(offsets) == str or type(offsets) == Path:
        offsets = np.loadtxt(main_dir/offsets, delimiter="\t")
        offsets_table = True
        offset_start_index = num_files
    elif type(offsets) == float or type(offsets) == int:
        if offsets == 0:
            offset_string = ""
        offsets = np.full(num_files, offsets)
        offsets_table = True
        offset_start_index = num_files
    else:
        # if offset is detected during the ic matrix generation
        offsets = np.zeros((num_files, len(volt_indices)))
        if (save_dir/f"offsets.txt").exists():
            load_offset = np.loadtxt(save_dir/f"offsets.txt", delimiter="\t")*1e-3
            if len(load_offset.shape) == 1:
                offsets[:len(load_offset)] = load_offset.reshape(-1, 1)
            else:
                offsets[:len(load_offset)] = load_offset[:, [v-1 for v in volt_indices]]
            offset_start_index = len(load_offset)
        else:
            offset_start_index = 0

    
    # array to store i_coil; i_term; i_crit
    output = np.full((file_data.shape[0]*file_data.shape[1],2,3), np.nan)
    # get previous IcMatrix
    ic_folder = save_dir/f"Ic(Icoil_It2)_{volt_criterion*1e6:.1f}uV{offset_string}"
    ic_folder.mkdir(parents=True, exist_ok=True)
    
    # iterate over voltages
    for volt_index in volt_indices[::-1]:
        
        volt_string = "13"
        if volt_index == 2:
            volt_string = "23"
        if volt_index == 3:
            volt_string = "12"
        print(f"Generating IcMatrix for V{volt_string}")
        
        ic_pos_file = ic_folder/f"Ic{volt_string}(Icoil_It2)_{volt_criterion*1e6:.1f}uV{offset_string}.txt"
        ic_neg_file = ic_folder/f"-Ic{volt_string}(Icoil_It2)_{volt_criterion*1e6:.1f}uV{offset_string}.txt"
        if append and ic_pos_file.exists() and ic_neg_file.exists():
            ic_s_pos = load_IcMatrix(ic_pos_file)[:,2]*1e-6
            start_index = ic_s_pos.shape[0]
            if negative:
                ic_s_neg = load_IcMatrix(ic_neg_file)[:,2]*1e-6
                start_index = min(start_index, ic_s_neg.shape[0])
                output[:start_index, 1, volt_index-1] = ic_s_neg[:start_index]
                
            output[:start_index, 0, volt_index-1] = ic_s_pos[:start_index]
        else:
            start_index = 0
            
        start_index = min(start_index, offset_start_index)   
        
        if progressbar:    
            printProgressBar(0, num_files-start_index, prefix = 'Progress:', suffix = 'Complete', length = 50)
        for i, file in enumerate(files_generated[start_index:], start=start_index):
            # load data
            IV = load_IV(data_dir/file)    
        
            if not offsets_table:
                offsets[i, volt_index-1] = get_offset(IV[:,volt_index], 
                                        method=offset_method)
            
            crit_index = get_critical_current_idx(IV[:,0], 
                                                IV[:,volt_index], 
                                                volt_criterion, 
                                                offset=offsets[i, volt_index-1])
            if crit_index is not None:
                output[i, 0, volt_index-1] = IV[crit_index, 0]
            
            if negative:
                crit_neg_index = get_critical_current_idx(IV[:,0], 
                                                IV[:,volt_index], 
                                                volt_criterion, 
                                                negative=True,
                                                offset=offsets[i, volt_index-1])
                if crit_neg_index is not None:
                    output[i, 1, volt_index-1] = IV[crit_neg_index, 0]
                
            if progressbar and i%10 == 0:    
                printProgressBar(i-start_index + 1, num_files-start_index, prefix = 'Progress:', suffix = 'Complete', length = 50)
        
        ic_data = np.column_stack((file_data.reshape(-1,2)[:num_files], output[:num_files,:, volt_index-1]*1e6))
        
        save_IcMatrix(ic_pos_file, ic_data, delimiter=";")
        
    if offset_string != "":
        np.savetxt(save_dir/f"offsets.txt", offsets*1e3, delimiter="\t")
        
    if return_name_instead_of_data:
        return ic_pos_file
    else:
        return ic_data, offsets

def load_IV(file_path):
    data = np.loadtxt(file_path)
    data[:,0] = data[:,0]*1e-6
    data[:,1:] = data[:,1:]*1e-3
    return data

def live_icmatrix_from_file(main_dir, 
                            files_generated,
                            ic_matrix_location, 
                            volt_criterion, 
                            offset=None,
                            volt_index=[1],
                            append=False,
                            update_interval=5,
                            offset_method=("derivative=0", 5e-7, 0.1),
                            negative=False,
                            **plotting_kwargs):
    
    if volt_index == 0:
        raise ValueError("volt_index must be 1 or higher, because 0 is reserved for current index")
    
    volt_string = "13"
    if volt_index == 2:
        volt_string = "23"
    if volt_index == 3:
        volt_string = "12"  
    
    offset_string = "_offs"
    if offset == 0:
        offset_string = ""  
    
    # loads files that havent been loaded yet and gets critical current and offset
    # and then plots it live
    main_dir = Path(main_dir)
    ic_matrix_file = main_dir/ic_matrix_location/f"Ic{volt_string}(Icoil_It2)_{volt_criterion*1e6:.1f}uV{offset_string}.txt"
    
    data, _ = generate_IcMatrix(main_dir, 
                                files_generated, 
                                volt_criterion, 
                                volt_index=volt_index,
                                offsets=offset,
                                negative=negative,
                                append=append,
                                offset_method=offset_method,)

         
    data_form = format_IcMatrix(data)
    coils = data_form[0]
    terms = data_form[1]
    crits = data_form[2]
    
    plt.ion()
    fig, ax = plt.subplots()
    _, color_matrix, cbar = plot_IcMatrix(coils, terms, crits, 
                                    ax=ax, 
                                    return_plotting_objects=True,
                                    close=False, **plotting_kwargs)
    fig.canvas.draw()
    
    prev_mod_time = os.path.getmtime(main_dir/files_generated)
    start = perf_counter()
    while True:
        curr_mod_time = os.path.getmtime(main_dir/files_generated)
        end = perf_counter()

        # If the modification time has changed, the file has been updated
        if end-start > update_interval and curr_mod_time != prev_mod_time:
            start = perf_counter()
            # load new files
            
            data, _ = generate_IcMatrix(main_dir, 
                            files_generated, 
                            volt_criterion, 
                            volt_index=volt_index,
                            offsets=offset,
                            negative=negative,
                            append=append,
                            progressbar=False,
                            offset_method=offset_method,)

            coils, terms, crits = format_IcMatrix(load_IcMatrix(ic_matrix_file))
            
            color_matrix.remove()
            _, color_matrix, _ = plot_IcMatrix(coils, terms, crits, 
                                         ax=ax, close=False,
                                         return_plotting_objects=True, 
                                         colorbar=False,
                                         **plotting_kwargs)
            cbar.update_normal(color_matrix)
            fig.canvas.draw()
            
    
            prev_mod_time = curr_mod_time

            
        # This will run the GUI event
        # loop until all UI events
        # currently waiting have been processed
        fig.canvas.flush_events()
            
        # check if gui is closed
        if not plt.fignum_exists(fig.number):
            break
    
    


    