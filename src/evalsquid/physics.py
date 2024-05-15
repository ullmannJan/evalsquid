from evalsquid.constants import PHI_0
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import savgol_filter

def effective_area(delta_B):
    return PHI_0 / delta_B


class mSQUID:
    def __init__(self, n_junctions):
        self.n_junctions = n_junctions

    def get_theoretical_displacement(self, a_2, beta_L):
        return 0.5 + a_2 * beta_L / self.n_junctions


def get_offset(voltage, method=("derivative=0", 1e-4, 0.1)):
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
            
            # separate consecutive values that lie below the criterion into "islands"
            islands = np.split(derivative_idxs, np.where(np.diff(derivative_idxs) != 1)[0]+1)
            max_island_idx = np.argmax([len(island) for island in islands])
            
            # calculate start and end index of the offset region
            offset_region_start_idx = max(islands[max_island_idx][0], min_idx)
            offset_region_end_idx = min(offset_region_start_idx + len(islands[max_island_idx]), max_idx)

            offset = np.mean(IV_top_to_bottom[offset_region_start_idx:offset_region_end_idx])
            
            return offset   
        
        case _:
            raise ValueError("Invalid method provided. Please provide a valid method.")

def get_critical_current(current, voltage, voltage_krit, method="simple", offset=None):
    
    if offset is not None:
        voltage -= offset
        
    match method:
        case "simple":
            sweep_up = voltage[:int(len(voltage)/4)]
            idx = np.argmin(np.abs(sweep_up - voltage_krit))
            if sweep_up[idx] > voltage_krit*2:
                # if the voltage is too high, the critical current has to be calculated from the other side
                sweep_up = voltage[-int(len(voltage)/4):]
                idx = np.argmin(np.abs(sweep_up - voltage_krit))
                
            return current[idx]
            

if __name__ == "__main__":
    current = np.concatenate((np.linspace(0,1,1000), np.linspace(1,-1,1000), np.linspace(-1,0,1000)))
    offset = 0.04
    voltage = current**3 - offset

    print(get_offset(voltage)) 