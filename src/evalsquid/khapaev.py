"""
This module contains helpful functions for khapaev simulations

Methods
-------
def extract_A_eff (data_path, var_param_file='var_param.txt', data_file='Simulations_pb_3.txt'):
    extract the effective area from output_files of khapaev simulations with pb=3

"""

import numpy as np
import pandas as pd
from re import search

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