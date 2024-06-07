from evalsquid.constants import PHI_0
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import savgol_filter

def effective_area(delta_B):
    return PHI_0 / delta_B

def area_to_radius(area):
    return np.sqrt(area / np.pi)


class mSQUID:
    def __init__(self, n_junctions):
        self.n_junctions = n_junctions

    def get_theoretical_displacement(self, a_2, beta_L):
        return 0.5 + a_2 * beta_L / self.n_junctions


def get_offset(voltage, method=("derivative=0", 5e-7, 0.1)):
    """
    Calculate the offset value of a given voltage array.

    Parameters:
    voltage (array-like): The input voltage array.
    method (tuple, optional): A tuple specifying the method parameters. 
            The tuple should have the following format:
            - ("derivative=0", float(), float()): Method for calculating the offset.
                The first element is a string specifying the method name.
                The second element is a float specifying the derivative criterion.
                The third element is a float specifying the voltage near zero.

    Returns:
    float: The calculated offset value.

    Raises:
    None
    """
    
    match method:
        
        case ("derivative=0", float(), float()):
            _, derivative_criterion, volt_near_zero = method
            
            num_points = len(voltage)
            # the range around zero where we want to look for the offset
            # sliding window size
            windowsize = int((num_points/2)/200)
            border = int(windowsize/10)

            # find area around zero
            IV_top_to_bottom = voltage[int(num_points/4)+border:int(3*num_points/4)-border]
            offset_range_idxs = np.where(np.abs(IV_top_to_bottom) < volt_near_zero)[0]
            # get min and max indices
            min_idx = np.min(offset_range_idxs)
            max_idx = np.max(offset_range_idxs)

            # calculate derivative
            IV_derivative_smooth = np.gradient(savgol_filter(IV_top_to_bottom, windowsize, 2))
            derivative_idxs = np.where(np.abs(IV_derivative_smooth) < derivative_criterion)[0]
            
            # plt.plot(IV_derivative_smooth)
            # plt.show()
            
            # separate consecutive values that lie below the criterion into "islands"
            islands = np.split(derivative_idxs, np.where(np.diff(derivative_idxs) != 1)[0]+1)
            max_island_idx = np.argmax([len(island) for island in islands])
            
            # calculate start and end index of the offset region
            offset_region_start_idx = max(islands[max_island_idx][0], min_idx)
            offset_region_end_idx = min(offset_region_start_idx + len(islands[max_island_idx]), max_idx)

            if offset_region_start_idx >= offset_region_end_idx:
                offset = 0
            else:
                offset = np.mean(IV_top_to_bottom[offset_region_start_idx:offset_region_end_idx])
            
            return np.nan_to_num(offset)   
        
        case _:
            raise ValueError("Invalid method provided. Please provide a valid method.")

def get_critical_current_idx(current, 
                             voltage, 
                             volt_criterion, 
                             method="simple", 
                             negative=False,
                             offset=None):
    """
    Get the index of the critical current based on the given voltage array.
    it is thereby assumed that the IV is swept from 0 -> +I -> 0 -> -I -> 0

    Parameters:
        current (array-like): The current values.
        voltage (array-like): The voltage values.
        volt_criterion (float): The critical voltage criterion in SI units.
        method (str, optional): The method to use for finding the critical current index. Defaults to "simple".
        offset (float, optional): The voltage offset to subtract from the voltage values. Defaults to None.

    Returns:
        int: The index of the critical current.

    Raises:
        None

    """
    
    if offset is not None:
        voltage = voltage + offset
        
    match method:
        case "simple":
            if negative: 
                start_idx = int(len(voltage)/2)
                # minus because the voltage is negative in resistive state
                sweep_up = -voltage[start_idx:int(3*len(voltage)/4)]
            else:
                start_idx = 0
                sweep_up = voltage[start_idx:int(len(voltage)/4)]
            # get last value that is still under the critical voltage
            idxs = np.where(sweep_up > volt_criterion)[0]
            idx = 0
            if len(idxs) != 0:
                idx = idxs[0]
            # if that is the first index it means all voltages are higher than the voltage
            # criterion, thus we need to look at the last quarter of the voltage array          
            if idx == 0:
                if negative:
                    start_idx = int(len(voltage)/4)
                    # minus because the voltage is negative in resistive state
                    sweep_up = -voltage[start_idx:int(len(voltage)/2)]
                else:
                    start_idx = int(3*len(voltage)/4)
                    sweep_up = voltage[start_idx:]
                    
                # get last value that is still under the critical voltage
                idcs = np.where(sweep_up > volt_criterion)[0]
                
                if len(idcs) != 0:
                    idx = idcs[0]
                else:
                    # end of the voltage region we are looking at
                    idx = int(len(voltage)/4)-1
                    
            # print(idx) 
            return idx + start_idx
            