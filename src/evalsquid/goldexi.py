"""
Module that contains all kind of useful functions for the use with goldexi
"""
import numpy as np
from pathlib import Path
import re
import matplotlib.pyplot as plt
from math import ceil
from scipy.signal import savgol_filter, find_peaks

from .constants import PHI_0
from .strings import print_unit, num_2_si_factor, print_name_value_unit, tex_
from .plotting import plot_env

def load_dat_file(file_path, lastrow_zeros=False, **kwargs):
    """
    loads data of .dat goldexi file into numpy array
    
    Parameters
    ----------
    file_path: str/pathlib.Path
        Path to goldexi.dat file
    lastrow_zeros: bool
        IV families have zeros in last row. if true, remove them
    kwargs: dict
        kwargs for np.loadtxt
    """
    data = np.loadtxt(file_path, delimiter='\t', **kwargs)
    if lastrow_zeros:
        data = data[:-1,:]
    return data

def extract_I_from_goldexi_ini (filename, regex, unit=1):
    # extraterminal current from file
    """
    extract names of curves from .ini file of goldexi

    Parameters
    ----------
    file_path: str/pathlib.Path
        Path to goldexi.ini file
    regex: str
        regular expression to extract value from line,
        first group of regex should be extracted number second group should be the multiplier in the unit (m,µ,n,p, etc.)
    unit: int
        value to multiply output with
    """

    contents = Path(filename).read_text()
    findings = re.findall(regex, contents)
    output = np.empty(len(findings), dtype=float)

    # iterate over all found strings
    # extract terminal current and normalize into SI units
    for i, find in enumerate(findings):
        find_num = float(find[0])*unit
        match find[1]:
            case 'T':
                output[i] = find_num * 1e12
            case 'G':
                output[i] = find_num * 1e9
            case 'M':
                output[i] = find_num * 1e6
            case 'k':
                output[i] = find_num * 1e3
            case '':
                output[i] = find_num
            case 'm':
                output[i] = find_num * 1e-3
            case 'µ':
                output[i] = find_num * 1e-6
            case 'n':
                output[i] = find_num * 1e-9
            case 'p':
                output[i] = find_num * 1e-12
                
    return output 
    
def load_IcH(file_path, 
             interv_i_coil=None, 
             swp='+-', 
             extra_stats=False, 
             **kwargs):
    """
    loads data of .dat goldexi file into numpy array 
    and seperates it into I_coil and I_crit
    
    Parameters
    ----------
    file_path: str/pathlib.Path
        Path to goldexi.dat file
    interv_i_coil: tuple(num, num)
        interval of I_coil that should be extracted
    swp: str
        whether the data consists of backward and forward sweep or only one of the two
    extra_stats: bool
        whether to read data like voltage kriterion from goldexi.ini
    kwargs: dict
        kwargs for np.loadtxt
    """

    # load data
    data = load_dat_file(file_path, **kwargs)
    I_coils = data[:,::2]
    I_crits = data[:,1::2]

    # cut data
    if interv_i_coil is None:
        min_coil_idx = 0
        max_coil_idx = None
    else:
        if '+' in swp and '-' in swp:
            min_coil_idx = np.argmin(np.abs(I_coils[:int(len(I_coils)/2)]-interv_i_coil[0]), axis=0)[0]
            max_coil_idx = np.argmin(np.abs(I_coils[:int(len(I_coils)/2)]-interv_i_coil[1]), axis=0)[0]
        else:
            min_coil_idx = np.argmin(np.abs(I_coils-interv_i_coil[0]), axis=0)[0]
            max_coil_idx = np.argmin(np.abs(I_coils-interv_i_coil[1]), axis=0)[0]

    I_coils = I_coils[min_coil_idx:max_coil_idx]
    I_crits = I_crits[min_coil_idx:max_coil_idx]

    # see if extra data from .ini file should be extracted
    if extra_stats:
        with open(Path(file_path).with_suffix('.ini')) as file:
            content = file.read()
            voltage_crit = float(re.search(r'Ic\(H\)Criterion=[-+]?([0-9]*[.])?[0-9]+([eE][-+]?\d+)?', content).group()[15:])

            stats = dict(voltage_criterion=voltage_crit)
        return I_coils, I_crits, stats

    return I_coils, I_crits
    
def plot_IcH(I_coils, I_crits, 
             coil_factor=1, 
             second_coil_factor=None,
             crit_factor=1,
             ax=None,
             units=(1e-3, 1e-6),
             figsize=(4.5,3), 
             which_lines=slice(0,None),
             show=False, close=True, tight_layout=False, save_loc=None,
             transform_axis=(0,0,1,1),
             **plot_params):
    """
    plots I_c(H) from loaded data
    
    Parameters
    ----------
    I_coils: np.array
        data loaded with load_IcH
    I_crits: np.array
        data loaded with load_IcH
    coil_factor: None/float
        factor that describes the relation between coil current and magnetic field
        in Tesla/Ampere 
    second_coil_factor: None/float
        factor for phi_0 axis at top, usually 1/mod_width
    crit_factor: None/float
        multiplier of critical current form normalization
    ax: plt.axis()
        ax that is returned by plt.subplots() to enable multiple plots of IcH
    figsize: tuple(float, float)
        size of plt.figure()
    title: str
        title of plot
    which_lines: slice object / np.array(dtype=int)
        selection of lines that are plotted
    show: bool
        whether to show the figure at the beginning
    close: bool
        whether to close the figure at the and
    tight_layout: bool
        whether to use plt.tight_layout or not, can not be used together with scale_axis
    ax: plt.axis()
        ax that is returned by plt.subplots() to enable multiple plots of IcH
    transform_axis: tuple (x_shift, y_shift, x_scale, y_scale)
        Tuple that contains  x_shift, y_shift, x_scale, y_scale to transform axis
    save_loc: str, pathlib.Path, None
        location where to save the diagram. If None, nothing is saved
    **plot_params: dict
        other options for plt.plot()
    """
    I_coil = I_coils[:,which_lines]
    I_crit = I_crits[:,which_lines]
    
    if ax is None:
        _,ax = plt.subplots(figsize=figsize)
        if transform_axis is None:
            transform_axis = (0,0.05, 1, 1)
    
    ax.plot(I_coil*coil_factor/units[0], I_crit*crit_factor/units[1], **plot_params)
    if coil_factor == 1:
        ax.set_xlabel(print_name_value_unit("I", "coil", unit=num_2_si_factor(units[0])+r"\ampere"))
    else:
        ax.set_xlabel(print_name_value_unit("B", unit=num_2_si_factor(units[0])+r"\tesla"))
    if second_coil_factor is not None:
        f = lambda x: x/coil_factor*second_coil_factor*units[0]
        g = lambda x: x/coil_factor/second_coil_factor*units[0]
        ax2 = ax.secondary_xaxis("top", functions=(f,g), zorder=1)
        ax2.set_xlabel(print_name_value_unit("\phi", "a"), va='bottom')
        ax.tick_params(top=False, which='both')
        ax2.tick_params(axis="x", direction='in', which='both')
    if crit_factor == 1:
        # ax.set_ylabel(r"$I_{\text{c}}$ " + print_unit(r"\micro\ampere"))
        ax.set_ylabel(print_name_value_unit("I", "c", unit=num_2_si_factor(units[1])+r"\ampere"))
    else:
        ax.set_ylabel(print_name_value_unit("i","c"))
    ax.grid(which='major', alpha=0.5)
    ax.grid(which='minor', alpha=0.1)

    plot_env(show=show, 
             close=close, 
             tight_layout=tight_layout, 
             save_loc=save_loc, 
             ax=ax,
             transform_axis=transform_axis)

    return ax

def extract_Icmax_from_IcH(I_coils, I_crits, 
                        which_lines=slice(0,None),
                        disable_check=False,
                        check_width=0.20,
                        plot_diagram=False, 
                        swp='+-', 
                        filter_params={'window_length': 51, 'polyorder': 3},
                        find_peak_params={'distance': 50, 'prominence': 5e-6}):

    """
    Return the maximum critical current in Ampere

    Parameters
    ----------
    I_coils: np.array
        data loaded with load_IcH
    I_crits: np.array
        data loaded with load_IcH
    which_lines: slice
        select lines to extract I_0 from
    plot_diagram: bool
        option to graph the Ic(H) to see whether peak analysis works
    filter_params: dict
        options that get passed to savgol_filter from scipy.signal
    find_peaks_params: dict
        options that get passed to find_peaks from scipy.signal  
    check_width: float
        width for checking that maximum is aligned with the actual oscillations of IcH   
    """

    I_coils = I_coils[:,which_lines]
    I_crits = I_crits[:,which_lines]

    I_0_index = np.argmax(I_crits, axis=0)
    
    # TODO: compare that maximum with the smoothed curves with find_peaks_in_IcH
    # for i in range(len(I_crits)) :
    #     peaks, peak_coil_currents = find_peaks_in_IcH(, swp=swp, filter_params=filter_params, find_peak_params=find_peak_params)
    
    if plot_diagram:
        plt.figure()
        plt.plot(I_coils ,I_crits)
        for i, maximum in enumerate(I_0_index):
            plt.axvline(I_coils[maximum, i], label="i")

        plt.ylabel(r"I\_crit [A]")
        plt.xlabel(r"I\_coil [A]")
        plt.show()
        plt.close()



    # test if the found maxima is close to a smooth curved peak
    # if not disable_check:
    #     assert ((I_coils[I_0_index]-peak_coil_currents) > (np.max(I_coils) - np.min(I_coils))*check_width).any()

    # return maximum critical current
    if len(I_crits.shape) == 1:
        return I_crits[I_0_index]
    else:
        return np.diag(I_crits[I_0_index, :])

def find_peaks_in_IcH(I_coils, I_crits,
                      which_line=0, 
                      plot_diagram=False, 
                      swp='+-', 
                      start_peak = 5,
                      end_peak = 5,
                      smooth_data = True,
                      filter_params={'window_length': 51, 'polyorder': 3}, 
                      find_peak_params={'distance': 50, 'prominence': 5e-6}):

    """
    Parameters
    ----------
    I_coils: np.array
        data loaded with load_IcH
    I_crits: np.array
        data loaded with load_IcH
    which_line: integer
        select critical current line to analyse
    swp: str
        which sweep was used
    start_peak
        how many points to neglect for search of peaks.
        if peaks are in there, they are cut
    end_peak: int
        numbers of points neglected for search of points
        in case of sweep +- it is the points in the middle of the data that are cut out
    smooth_data: bool
        whether to smooth the data before analyzing
    plot_diagram: bool
        option to graph the Ic(H) to see whether peak analysis works
    filter_params: dict
        options that get passed to savgol_filter from scipy.signal
    find_peaks_params: dict
        options that get passed to find_peaks from scipy.signal    
    """


    I_coils = I_coils[:, which_line]
    I_crits = I_crits[:, which_line]
    
    if smooth_data:
        I_crits_smooth = savgol_filter(I_crits, **filter_params)
    else:
        I_crits_smooth = I_crits
        
    if plot_diagram:
        plt.plot(I_coils,I_crits)
        plt.plot(I_coils,I_crits_smooth)
        plt.ylabel(r"I\_crit [A]")
        plt.xlabel(r"I\_coil [A]")

    if '+' in swp and '-' in swp:
          
        one_way, other_way = np.array_split(I_crits_smooth, 2)
        peaks_one_way, _ = find_peaks(one_way[start_peak:len(one_way)-end_peak-1], **find_peak_params)
        peaks_other_way, _ = find_peaks(other_way[end_peak:len(other_way)-start_peak-1], **find_peak_params)
        
        if len(peaks_one_way) != len(peaks_other_way):
            plt.show()
            raise ValueError("the amount of peaks is not the same in both directions")
        peak_currs = [I_coils[peaks_one_way], I_coils[len(one_way)+peaks_other_way]]
        peaks = np.append(peaks_one_way, len(one_way)+peaks_other_way)
        
    else:
        peaks, _ = find_peaks(I_crits_smooth, **find_peak_params)
        
        # remove start and end point, because the will most definitely not be real maxima
        peaks = [peak for peak in peaks if peak >= start_peak or peak <= len(I_crits_smooth)-end_peak-1]
        peak_currs = I_coils[peaks]

    if plot_diagram:
        for peak in peaks:
            print(peak, I_coils[peak])
            plt.axvline(I_coils[peak])
        plt.show()

    return peaks, peak_currs

def extract_A_eff_from_IcH(I_coils, I_crits, coil_factor, 
                           which_lines=0, 
                           **kwargs):  
    """
    extracts the effective Area in m^2

    Parameters
    ----------
    I_coils: np.array
        data loaded with load_IcH
    I_crits: np.array
        data loaded with load_IcH
    coil_factor: None/float
        factor that describes the relation between coil current and magnetic field
        in T/A 
    which_lines: int/slice/array(int)
        which lines to use for extraction
    kwargs: dict
        optional arguments for find_peaks_in_IcH
    
    Returns
    ----------
    effective Area as digit or tuple when used for several lines
    """
    
    mod_width_A = extract_modulation_width_from_IcH(I_coils, I_crits, which_lines=which_lines, **kwargs) 
    
    A_eff = PHI_0 / (coil_factor*mod_width_A)
    return A_eff

def extract_modulation_width_from_IcH(I_coils, I_crits, which_lines=0, **kwargs):
    """
    get average distance between peaks in goldexi IcH in Ampere

    Parameters
    ----------
    I_coils: np.array
        data loaded with load_IcH
    I_crits: np.array
        data loaded with load_IcH
    which_lines: int/ array(int)
        indices of I_crits where mod width is extracted
    kwargs: dict
        optional arguments for find_peaks_in_IcH
    """
    # check if there it is a single line or several
    if not isinstance(which_lines, int):
        mod_widths = np.empty(len(which_lines))
    else:
        mod_widths = np.empty(1)
        which_lines=[which_lines]

    for i, line in enumerate(which_lines):
        _ , I_coils_max = find_peaks_in_IcH(I_coils, I_crits, which_line=line, **kwargs)
        # test if there are up and down sweep or just one direction
        if  isinstance(I_coils_max[0], np.ndarray):
            I_coils_max = np.mean(np.sort(I_coils_max), axis=0)
        else:
            I_coils_max.sort()
        mod_widths[i] = np.mean(np.diff(I_coils_max))
    return mod_widths

def load_V_phi(file_name, 
               lastrow_zeros=True, 
               transpose=False,
               regex='NameOfCurve\d+=.+\(I_H=([+-]?\d+(?:\.\d+)*) (|m|µ|n|p)A\)', 
               **load_kwargs):
    """
    load data from goldexi .dat file and .ini file

    Parameters
    ----------
    file_name: str/pathlib.Path
        path to .dat goldexi file
    lastrow_zeros: bool
        whether one wants to neglect the zeros, goldexi produces for IV families 
    transpose: bool
        transpose data if voltage is on x-axis in data
    regex: str
        regex that looks for curves we want to find.
        default 'NameOfCurve\d+=.+\(I_H=([+-]?\d+(?:\.\d+)*) (|m|µ|n|p)A\)' 
    **load_kwargs: 
        options to np.loadtxt() 
        
    Returns
    ----------
    I_coils: np.array
        coil currents
    V_s: np.array
        voltages
    I_var: np.array
        variable currents
    """

    file_path_dat = Path(file_name)
    file_path_ini = file_path_dat.with_suffix('.ini')

    data = load_dat_file(file_path_dat, lastrow_zeros=lastrow_zeros, **load_kwargs)
    if transpose:
        I_coils = data[:,1::2]
        V_s = data[:,::2]
    else:
        I_coils = data[:,::2]
        V_s = data[:,1::2]

    I_var = extract_I_from_goldexi_ini(file_path_ini, regex)
    
    if I_coils.shape[1] != V_s.shape[1]:
        raise ValueError("I_coils and V_s have different lengths")
    if I_coils.shape[1] != len(I_var) and (I_coils[:,-1] == 0).all() and (V_s[:,-1] == 0).all():
        I_coils = I_coils[:,:-1]
        V_s = V_s[:,:-1]
        print("I_var and I_coils have different lengths, but last row of I_coils and V_s is zero")
    
    return I_coils, V_s, I_var 

def plot_V_phi(I_coils, V_s, I_var, 
               ax=None, 
               coil_factor=1, 
               second_coil_factor=None,
               which_lines=slice(0,None), 
               which_voltage='V13',
               units=(1, 1, 1),
               max_indices=None, 
               figsize=(5.7,3.15), 
               show=False, close=True, tight_layout=False, save_loc=None,
               transform_axis=(+0.04,0.025, 0.75, 0.95),
               **plot_params):
    """
    plotting V(phi)s very easily in a nice way

    Parameters
    ----------
    I_coils: np.array
        I_coils from load_V_phi
    V_s: np.array
        V_s from load_V_phi
    I_var: np.array
        I_var from load_V_phi
    ax: plt.axis()
        ax that is returned by plt.subplots() to enable multiple plots of IcH
    coil_factor: None/float
        factor that describes the relation between coil current and magnetic field
        in T/A 
    second_coil_factor: None/float
        factor for phi_0 axis at top, usually 1/mod_width
    which_lines: slice
        select which lines to plot
    max_indices: array
        where and whether to plot maxima
    fig_size: tuple(float, float)
        figsize of figure
    **plot_env_kw
        other options for plotting.plot_env()
    """
    
    match which_voltage:
        case 'V13':
            V_s = V_s[:,::3]
            I_var = I_var[::3]
            I_coils = I_coils[:,::3]
        case 'V12':
            V_s = V_s[:,1::3]
            I_var = I_var[1::3]
            I_coils = I_coils[:,1::3]
        case 'V23':
            V_s = V_s[:,2::3]
            I_var = I_var[2::3]
            I_coils = I_coils[:,2::3]
        case None:
            pass

    if ax is None:
        _, ax = plt.subplots(figsize=figsize)

    ax.plot(I_coils[:,which_lines]/units[0]*coil_factor,
             V_s[:,which_lines]/units[1], 
             label=[ rf"\num[round-mode=places, round-precision=1]{{{x}}}" for x in I_var[which_lines]/units[2]],
             **plot_params)
    
    if max_indices is not None:
        for i, m in enumerate(max_indices[which_lines]):
            plt.axvline(I_coils[m,i]*units[0], linestyle="--")
    
    if coil_factor == 1:
        ax.set_xlabel(r"$I_{\text{coil}}$ " + print_unit(fr"{num_2_si_factor(units[0])} \ampere"))
    else:
        ax.set_xlabel(r"$B$ " + print_unit(fr"{num_2_si_factor(units[0])}  \tesla"))
    if second_coil_factor is not None:
        f = lambda x: x/coil_factor*second_coil_factor*units[0]
        g = lambda x: x/coil_factor/second_coil_factor/units[0]
        ax2 = ax.secondary_xaxis("top", functions=(f,g), zorder=1)
        ax2.set_xlabel(print_name_value_unit("\phi", "a", unit=r"\Phizero"), va='bottom')
        ax.tick_params(top=False, which='both')
        ax2.tick_params(axis="x", direction='in', which='both')

    ax.set_ylabel("$V$ " + print_unit(fr"{num_2_si_factor(units[1])} \volt"))
    ax.grid(which='major', alpha=0.5)
    ax.grid(which='minor', alpha=0.1)
    ax.legend(loc='center left', 
               bbox_to_anchor=(1, 0.5), title=print_name_value_unit("I", "term", unit=fr"{num_2_si_factor(units[2])} \ampere"))
    plot_env(show=show, 
             close=close, 
             tight_layout=tight_layout, 
             save_loc=save_loc, 
             ax=ax, 
             transform_axis=transform_axis)
    return ax

def V_phi_analysis_old(I_coils, V_13s, I_var, 
                       v_threshold, 
                       plot_diagram=False, 
                       which_lines=slice(0, -1)):
    """
    get average distance between peaks in goldexi IcH assuming sweep up-down

    Parameters
    ----------
    I_coils: np.array
        I_coils from load_V_phi
    V_13s: np.array
        V_13s from load_V_phi
    I_var: np.array
        I_var from load_V_phi
    v_threshold: float
        voltage that is seen as != 0
    plot_diagram: bool
        whether to show diagrams to see what is going on
    which_lines: slice object / list / np.array(dtype=int)
        option to select lines that should be drawn
    load_kwargs: dict
        optional arguments for goldexi.load_dat_file
    """

    middle_index = ceil(V_13s.shape[0]/2)
    V_13s_up = V_13s[:middle_index,:]
    V_13s_dw = V_13s[middle_index:,:]
    
    no_of_lines = V_13s.shape[1]

    #find maxima of curves
    max_indices = np.argmax(V_13s, axis=0)
    V_maxs = np.diag(V_13s[max_indices,:])
    
    # find indices where threshold is broken and at least consec_cond+1 many consecutive values are also above threshold
    consec_condition = 20  
    jumps = [None] * no_of_lines

    for i in range(no_of_lines):
        above_thresh_up = np.argwhere(V_13s_up[:,i] > v_threshold).flatten()
        above_thresh_dw = middle_index + np.argwhere(V_13s_dw[:,i] > v_threshold).flatten()

        up = dw = None
        if not above_thresh_up.size == 0:
            # split into arrays of consecutive indices
            splits = np.split(above_thresh_up, np.array(np.where(np.diff(above_thresh_up) != 1)[0]+1))
            # get start and end of these consecutive regions if there far enough apart
            up = [[split[0], split[-1]] for split in splits if split[-1]-split[0] > consec_condition]

        if not above_thresh_dw.size == 0:
            # split into arrays of consecutive indices
            splits = np.split(above_thresh_dw, np.array(np.where(np.diff(above_thresh_dw) != 1)[0]+1))
            # get start and end of these consecutive regions if there far enough apart
            dw = [[split[0], split[-1]] for split in splits if split[-1]-split[0] > consec_condition]

        jumps[i] = [up, dw]

    # order data into data structure to easily manage
    jumps_order = []
    for line in jumps:
        if line[0] and line[1] and len(line[0]) == len(line[1]):
            pairs = np.zeros((len(line[0]), 2, 2),dtype=int)
            for i, swp in enumerate(line):
                for j, jump_pair in enumerate(swp):
                    if not ((jump_pair[0] == 0) or (jump_pair[0] == middle_index) or (jump_pair[1] == middle_index-1) or (jump_pair[1] == len(V_13s)-1)):
                        pairs[j, i, :] = np.array(jump_pair)
            jumps_order.append(pairs)
        else:
            jumps_order.append(np.zeros((1, 2, 2),dtype=int))
            print('ahh')

    widths = np.empty((no_of_lines, 2))
    for l, line in enumerate(jumps_order):
        print(l)
        for i in range(len(line)):
            for j in range(2):
                if line[i,j,0] != 0 and line[i,j,1] != 0:
                    width = line[i,j,1] - line[i,j,0]
                    width_curr = I_coils[line[i,j,1],l] - I_coils[line[i,j,0],l] 
                    print(l, width_curr)
                    widths[l, j] = width_curr
                else:
                    widths[l, j] = np.nan

    print(widths)

    if plot_diagram:
       
        plot_V_phi(I_coils, V_13s, I_var, which_lines, max_indices)

        plt.plot(V_13s[:,which_lines]*1e6, label=I_var[which_lines])
        plt.axhline(v_threshold*1e6)

        #if one wants to see all lines , also the ones where you can't find a width
        # for line in jumps[which_lines]:
        #     for swp in line:
        #         if swp:
        #             for jump_pair in swp:
        #                 #print(jump_pair)
        #                 plt.axvline(jump_pair[0], c="r")
        #                 plt.axvline(jump_pair[1], c="r")

        for line in jumps_order[which_lines]:
            for i in range(len(line)):
                for j in range(2):
                    if (line[i,j,0] != 0):
                        plt.axvline(line[i,j,0], c="r")
                    if (line[i,j,1] != 0):
                        plt.axvline(line[i,j,1], c="r")
        

        plt.show()
        plt.close()



    return V_maxs, widths

def V_phi_analysis(I_coils, V_s, I_var, 
                   mod_width = None,
                   which_voltage='V13', 
                   which_lines=0, 
                   interv_i_coil=None,
                   swp='+-',
                   plot_diagram=False,
                   filter_params = {'window_length': 101, 'polyorder': 2},
                   **mod_width_kwargs  ):
    """
    extract transfer-functions from v(phi)

    Parameters
    ----------
    I_coil, V_s, I_var 
        data from load_V_phi
    mod_width: num
        modulation width of V(Phi)
        if none it will be extracted automatically
    which_voltage: str
        either 'V13', 'V12' or 'V23'
    which_lines: slice/int/np.array(int)/list
        which lines to display
    interv_i_coil: None/Tuple(digit)
        interval of i_coil to use for analysis
    swp: str
        whether both or just one sweep was used
    plot_diagram: bool
        show plots to verify analysis
    filter_params: dict
        filter_params for the smoothing algorithm savgol_filter of scipy
    mod_width_kwargs:
        other kwargs for extract mod_width_kwargs 
    
    Returns
    ----------
    I_coils_max: np.array
        I_coils at maximum of V_s
    voltages_max: np.array
        voltages at maximum of V_s
    transfer_func: np.array
        transfer function of selected lines in V/Phi0 
    mod_width: num
        modulation width of V(Phi)
    """
    match which_voltage:
        case 'V13':
            V_s = V_s[:,::3]
            I_var = I_var[::3]
            I_coils = I_coils[:,::3]
        case 'V12':
            V_s = V_s[:,1::3]
            I_var = I_var[1::3]
            I_coils = I_coils[:,1::3]
        case 'V23':
            V_s = V_s[:,2::3]
            I_var = I_var[2::3]
            I_coils = I_coils[:,2::3]
        case None:
            pass

    # special case when only one line is investigated
    if isinstance(which_lines, int):
        which_lines = [which_lines]

    if interv_i_coil is None:
        min_coil_idx = 0
        max_coil_idx = None

        I_coils = I_coils[min_coil_idx:max_coil_idx, which_lines]
        V_s = V_s[min_coil_idx:max_coil_idx, which_lines]
    else:
        if '+' in swp and '-' in swp:
            min_coil_idx1 = np.argmin(np.abs(I_coils[:int(len(I_coils)/2)]-interv_i_coil[0]), axis=0)[0]
            max_coil_idx1 = np.argmin(np.abs(I_coils[:int(len(I_coils)/2)]-interv_i_coil[1]), axis=0)[0]
            min_coil_idx2 = int(len(I_coils)/2) + np.argmin(np.abs(I_coils[int(len(I_coils)/2):]-interv_i_coil[1]), axis=0)[0]
            max_coil_idx2 =int(len(I_coils)/2) + np.argmin(np.abs(I_coils[int(len(I_coils)/2):]-interv_i_coil[0]), axis=0)[0]
            
            I_coils = np.concatenate((I_coils[min_coil_idx1:max_coil_idx1, which_lines], 
                                     I_coils[min_coil_idx2:max_coil_idx2, which_lines]))
            V_s = np.concatenate((V_s[min_coil_idx1:max_coil_idx1, which_lines],
                                 V_s[min_coil_idx2:max_coil_idx2, which_lines]))
        else:
            min_coil_idx = np.argmin(np.abs(I_coils-interv_i_coil[0]), axis=0)[0]
            max_coil_idx = np.argmin(np.abs(I_coils-interv_i_coil[1]), axis=0)[0]
            
            I_coils = I_coils[min_coil_idx:max_coil_idx, which_lines]
            V_s = V_s[min_coil_idx:max_coil_idx, which_lines]
    
    V_smooth = np.empty_like(V_s)
    V_deriv = np.zeros_like(V_s)
    V_deriv_smooth = np.zeros_like(V_s)
    for i in range(V_smooth.shape[1]):
        V_smooth[:, i] = savgol_filter(V_s[:, i], **filter_params)
        V_deriv[:, i] = np.gradient(V_smooth[:,i], I_coils[:,i])
    #derivative via finite difference
    # V_deriv[2:-2] = (V_smooth[0:-4]/12 - 2/3*V_smooth[1:-3] + 2/3*V_smooth[3:-1] - V_smooth[4:]/12) / (I_coils[2:-2] - I_coils[3:-1])

    # smooth derivatives
    np.nan_to_num(V_deriv, copy=False)
    for i in range(V_deriv.shape[1]):
        V_deriv_smooth[:, i] = savgol_filter(V_deriv[:, i], **filter_params)

    # find mod_width if necessary
    if mod_width is None:
        mod_width = extract_modulation_width_from_IcH(I_coils, V_smooth, 
                                                      swp=swp, 
                                                      smooth_data=False,
                                                      which_lines=range(I_coils.shape[1]),
                                                      plot_diagram=plot_diagram,
                                                      **mod_width_kwargs)
        print(mod_width)
        mod_width = np.mean(mod_width)
    # find steepest points
    max_deriv_indices = np.argmax(V_deriv_smooth, axis=0)

    I_coils_max = np.diag(I_coils[max_deriv_indices])
    voltages_max = np.diag(V_smooth[max_deriv_indices])

    # get transfer function by averaging over some points around steepest point
    transfer_func = np.empty_like(I_coils_max)
    for i, max_index in enumerate(max_deriv_indices):
        transfer_func[i] = np.mean(V_deriv_smooth[max_index-3:max_index+3, i])*mod_width

    #plot helpful diagrams
    if plot_diagram:
        fig1 = plt.figure(1) 
        plt.plot(I_coils*1e3,
                 V_s*1e6)
        plt.plot(I_coils*1e3,
                 V_smooth*1e6)
        plot_V_phi_analysis(I_coils_max, 
                            voltages_max, 
                            transfer_func, 
                            mod_width, 
                            units=(1e-3,1e-6),
                            ax=plt.gca(), 
                            vert_extend=np.min(V_s)-np.max(V_s)/1.8e-6)
        plt.xlabel("I_coil [mA]")
        plt.ylabel("V [µV]")
        
        for voltage_line, idx_max in enumerate(max_deriv_indices):
            plt.axvline(I_coils[idx_max, voltage_line]*1e3, linestyle="--", c="red")

        # plotting derivatives
        fig2 = plt.figure(2) 
        plt.plot(I_coils*1e3,
                 V_deriv*1e6)
        plt.plot(I_coils*1e3,
                 V_deriv_smooth*1e6)
        plt.xlabel("I_coil [mA]")
        plt.ylabel("dV/dI_coil [µV/mA]")
        plt.show()
    
    return I_coils_max, voltages_max, transfer_func, mod_width

def plot_V_phi_analysis(I_coils, voltages, transfer_func, mod_width, 
                        ax, 
                        units=(1,1),
                        horz_extend=None, 
                        vert_extend=None,
                        coil_factor=1):

    """
    plot results of V_phi_analysis by showing fitted lines of transfer function

    Parameters
    ----------
    I_coils, voltages, transfer_func, mod_width
        results from V_phi_analysis
    horiz_extend: digit
        length of transfer function lines
    coil_factor:
        scale coil_current by this factor
    """

    mod_width = np.mean(mod_width)

    for i in range(I_coils.shape[0]):
        
        if horz_extend is not None:
            x = [I_coils[i]/units[0] * coil_factor-horz_extend, 
                I_coils[i]/units[0] * coil_factor+horz_extend]
            y = [voltages[i]/units[1]-horz_extend*transfer_func[i]/(units[1]/units[0]*mod_width*coil_factor), 
                voltages[i]/units[1]+horz_extend*transfer_func[i]/(units[1]/units[0]*mod_width*coil_factor)]
        if vert_extend is not None:
            x = [I_coils[i]/units[0] * coil_factor - vert_extend/transfer_func[i]*units[1]/units[0]*mod_width*coil_factor,
                 I_coils[i]/units[0] * coil_factor + vert_extend/transfer_func[i]*units[1]/units[0]*mod_width*coil_factor]
            y = [voltages[i]/units[1] - vert_extend,
                 voltages[i]/units[1] + vert_extend]
        

        ax.plot(x,y, "--", c='black')
        
def V_phi_horizontal_displacement(I_coils, voltages, transfer_func, mod_width, height_value=None):
    """
    calculate V(Phi) displacement by calculating distance of transfer function lines

    Parameters
    ----------
    I_coils, voltages, transfer_func, mod_width
        results from V_phi_analysis
    height_value: None, num
        height at which the distance of lines is measured.
        if None it will be calculated automatically
        
    Returns
    ----------
    horizontal_offset: np.array
        horizontal offset of transfer function lines
    """

    if height_value is None:
        height_value = np.mean(voltages)

    c = voltages / transfer_func - I_coils/ mod_width

    horizontal_offset = height_value / transfer_func - c

    return horizontal_offset
    

def plot_IV(data, 
            which_lines=slice(0,None,1), 
            units=(1,1), 
            label="", 
            ax=None,
            offset=0,
            invert_plotting_order=True,
            figsize=(4.2,3.15),
            show=False, close=True, tight_layout=False, save_loc=None,
            transform_axis=(0,0,1,1),
            **plot_params):
    """
    plotting IVs very easily in a nice way

    Parameters
    ----------
    which_lines: slice
        select which lines to plot
    units: tuple (float, float)
        tuple that contains scaling factors of units e.g. micro = 10e-6
    label: str
        labels of curves
    ax: plt.axis()
        ax that is returned by plt.subplots() to enable multiple plots of IcH
    offset: num
        offset of lines to place voltage free part on 0
    invert_plotting_order: bool
        invert the order of plotting wihtout changing the order in legend
    figsize: Tuple(num,num)
        figure size of the plot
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
    **plot_params
        other options for plotting.plot_env()
    """
    
    V = data[:,::2] - offset
    I = data[:,1::2]
    if ax is None:
        _, ax = plt.subplots(figsize=figsize)
        if transform_axis is None:
            transform_axis = (0,0.05,1,1)

    ax.plot(V[:,which_lines]*1/units[0], I[:,which_lines]*1/units[1], label=label, **plot_params)

    if invert_plotting_order:
        lines = ax.get_lines()
        for i, line in enumerate(lines, -len(lines)):
            line.set_zorder(abs(i))

    ax.set_xlabel("$V$"+print_unit(num_2_si_factor(units[0])+r"\volt", add_gap=True))
    ax.set_ylabel(tex_("I", "bias")+print_unit(num_2_si_factor(units[1])+r"\ampere", add_gap=True))
    ax.grid(which='major', alpha=0.5)
    ax.grid(which='minor', alpha=0.3, linestyle=":")
    plot_env(show=show, 
             close=close, 
             tight_layout=tight_layout, 
             save_loc=save_loc, 
             ax=ax, 
             transform_axis=transform_axis)
    return ax



if __name__ == '__main__':

    data = load_dat_file(Path(r'\\monimos\Messdaten\Jan\2023_05_19-D5_11\004_IcH_Icoil+-100m+swp.dat'))
    print(extract_A_eff_from_IcH(data, 0.1109, plot_diagram=True)*1e12, "um^2")