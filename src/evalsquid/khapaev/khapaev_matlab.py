import numpy as np
from evalsquid.khapaev import create_config_file
from evalsquid.khapaev.geometries.geometry_SOL_3line_bent_3cjj import geometry_SOL_3line_bent_3cjj

def create_3cjj_squid_config(filename,
                             layers = 1,
                             squid_diameter_um = 0.05,
                             squid_offset_x = 0.0,
                             squid_offset_y = 0.0,
                             ah = .002,
                             ahb = .002,
<<<<<<< HEAD
                             lmbd = .100,
                             pb = 3,
                             avg = "off",
                             bn = 0,
                             terminal_flag=[], 
                             reduced_terminals=False,
                             **kwargs):
=======
                             lmbd = 100,
                             pb = 3,
                             bn = 0,
                             terminal_flag=[], **kwargs):
>>>>>>> 974f0842aad641ba5310071848047cb82bea789f
    """
    Create a complete simulation file for Khapaev simulations.
    
    Parameters:
    -----------
    filename : str
        Output filename for the simulation file
    dayem_um to offset_y : geometry parameters (see geometry_SOL_3line_bent_3cjj)
    pb to hc : general simulation parameters (see write_general_parameters)
    
    Returns:
    --------
    nc : int
        Number of conductors
    geometry : ndarray
        Geometry array
    holes : ndarray
        Holes array
    """
    
    # Create the general parameters part of the file
    create_config_file(filename,
                       ells=[], 
                       nc = layers,
                       cond=[[n, -0.05, .0] for n in range(layers)],
                       hc=[[n+1, 1/layers] for n in range(layers)],
                       # grds=1e-3,
                       pb=pb,
                       ahb=ahb,
                       ah=ah,
                       lmbd=lmbd,
                       bn=bn,
<<<<<<< HEAD
                       avg=avg,
=======
                       avg="off",
>>>>>>> 974f0842aad641ba5310071848047cb82bea789f
                       ms={n: np.linspace(0,1,layers,endpoint=True)[n] if layers != 1 else 0.5 for n in range(layers)},
                       pointinpatch=[[n, 0, squid_offset_x, squid_offset_y - squid_diameter_um*0.6] for n in range(layers)],
                       pointinhole=[[n, n+1, squid_offset_x, squid_offset_y] for n in range(layers)],
                       **kwargs)
    
    # For each layer, create geometry and holes and write to file
    for n in range(layers):
<<<<<<< HEAD
        geometry, holes = geometry_SOL_3line_bent_3cjj(n, sq_diameter_um=squid_diameter_um,
                                                       reduced_terminals=reduced_terminals,)
        
        write_geometry(filename=filename, geometry=geometry, hole_edges=holes, 
                        terminal_flag=terminal_flag,
                        hole_number_offset=n)
        

def write_geometry(filename, geometry, hole_edges, terminal_flag,
                   hole_number_offset=0):
=======
        geometry, holes = geometry_SOL_3line_bent_3cjj(n, sq_diameter_um=squid_diameter_um)
        
        write_geometry(filename=filename, geometry=geometry, hole_edges=holes, 
                        terminal_flag=terminal_flag)
        

def write_geometry(filename, geometry, hole_edges, terminal_flag):
>>>>>>> 974f0842aad641ba5310071848047cb82bea789f
    """
    Write geometry and hole edges to a file in Khapaev format.
    
    Parameters:
    -----------
    filename : str
        Name of the file to write to
    geometry : ndarray
        Geometry array with conductor edges
    hole_edges : ndarray
        Hole edges array
    terminal_flag : list or array-like
        Indices of geometry edges that should be terminals
<<<<<<< HEAD
    hole_number_offset : int, optional
        Offset to add to hole numbering (default is 0)
=======
>>>>>>> 974f0842aad641ba5310071848047cb82bea789f
    """
    
    # Open file to append geometry
    with open(filename, 'a') as fid:
        
        # Define formats of different linetypes of geometry
        formatspec_line = 'ell\t{}\t{}\t{:.4f}\t{:.4f}\t{:.4f}\t{:.4f}'
        formatspec_arc_rad = 'ell\t{}\t{}\t{:.4f}\t{:.4f}\t{:.4f}\t{:.4f}\t{:.4f}'
        formatspec_arc_points = 'ell\t{}\t{}\t{:.4f}\t{:.4f}\t{:.4f}\t{:.4f}\t{:.4f}\t{:.4f}'
        formatspec_circ = formatspec_line
        
        # Add additional parts of format for terminals and holes
        formatspec_holes = ' h '
        formatspec_terminals = ' t '
        
        # Add linebreak to formatspec
        end_line_formatspec = '\n'
        
        # Preparing temp_start_vec which is used for checking when a hole is closed
        if hole_edges is not None and not np.all(np.isnan(hole_edges)):
            temp_start_vec_hole = hole_edges[0, :]
        
        # Counters for labeling terminals, conductors and holes
        terminal_counter = 1
        nc_counter = 0
        hole_counter = 1
        to = 0
        
        ## Writing edges of superconductor to file
        if geometry is None or np.all(np.isnan(geometry)):
            return
        
        for k in range(geometry.shape[0]):
            
            # Select the correct formatspec for linetype
            if geometry[k, 1] == 0:
                temp_formatspec = formatspec_line
                to = 6
            elif geometry[k, 1] == 1:
                temp_formatspec = formatspec_arc_rad
                to = 7
            elif geometry[k, 1] == 2:
                temp_formatspec = formatspec_arc_points
                to = 8
            elif geometry[k, 1] == 3:
                temp_formatspec = formatspec_circ
                to = 6
            
            # Test if terminal should be added. If terminal is added adjust
            # formatspec and increase terminal_counter by one.
            if k in terminal_flag:
                temp_formatspec = temp_formatspec + formatspec_terminals + str(terminal_counter) + end_line_formatspec
                terminal_counter = terminal_counter + 1
            else:
                temp_formatspec = temp_formatspec + end_line_formatspec
            
            # Write to file
            line_data = geometry[k, :to]
            # Convert to int for first two elements, float for rest
            formatted_line = temp_formatspec.format(
                int(line_data[0]), int(line_data[1]), 
                *line_data[2:to]
            )
            fid.write(formatted_line)
        
        ## Writing edges of holes to file
        if hole_edges is None or np.all(np.isnan(hole_edges)):
            return
        
        for k in range(hole_edges.shape[0]):
            
            # Select the correct formatspec for linetype
            if hole_edges[k, 1] == 0:
                temp_formatspec = formatspec_line
            elif hole_edges[k, 1] == 1:
                temp_formatspec = formatspec_arc_rad
            elif hole_edges[k, 1] == 2:
                temp_formatspec = formatspec_arc_points
            elif hole_edges[k, 1] == 3:
                temp_formatspec = formatspec_circ
            
            # Write to file
<<<<<<< HEAD
            formatted_line = (temp_formatspec + formatspec_holes + str(hole_counter+hole_number_offset) + end_line_formatspec).format(
=======
            formatted_line = (temp_formatspec + formatspec_holes + str(hole_counter) + end_line_formatspec).format(
>>>>>>> 974f0842aad641ba5310071848047cb82bea789f
                int(hole_edges[k, 0]), int(hole_edges[k, 1]),
                *hole_edges[k, 2:]
            )
            fid.write(formatted_line)
            
            # Test if hole is complete
            if check_loop_closed(temp_start_vec_hole, hole_edges[k, :]):
                hole_counter = hole_counter + 1
                
                if hole_edges.shape[0] > k + 1:
                    temp_start_vec_hole = hole_edges[k + 1, :]


def check_loop_closed(start_vec, end_vec):
    """
    Check if the coordinates where start_vec begins coincide with the coordinates 
    where end_vec ends. Input vectors are of the form (linetype, linetypeparameters) 
    e.g. for lines (0, x1, y1, x2, y2). If start_vec is a circle (linetype=3), 
    1 is returned.
    
    Parameters:
    -----------
    start_vec : array-like
        Starting vector with format (conductor, linetype, parameters...)
    end_vec : array-like
        Ending vector with format (conductor, linetype, parameters...)
    
    Returns:
    --------
    out : bool
        True if loop is closed, False otherwise
    """
    
    # Determining the coordinates of the starting point of lines with different line type
    x_start = 0
    y_start = 0
    
    x_end = 0
    y_end = 0
    
    # Line type 0: straight line
    if start_vec[1] == 0:
        x_start = start_vec[2]
        y_start = start_vec[3]
    
    # Line type 1: arc with radius
    if start_vec[1] == 1:
        x_start = start_vec[4] * np.cos(start_vec[5])
        y_start = start_vec[4] * np.sin(start_vec[5])
    
    # Line type 2: arc with points
    if start_vec[1] == 2:
        x_start = start_vec[2]
        y_start = start_vec[3]
    
    # Determining the coordinates of ending point of lines with different line type
    
    # Line type 0: straight line
    if start_vec[1] == 0:
        x_end = end_vec[4]
        y_end = end_vec[5]
    
    # Line type 1: arc with radius
    if start_vec[1] == 1:
        x_end = end_vec[4] * np.cos(start_vec[6])
        y_end = end_vec[4] * np.sin(start_vec[6])
    
    # Line type 2: arc with points
    if start_vec[1] == 2:
        x_end = end_vec[6]
        y_end = end_vec[7]
    
    out = (x_start == x_end) and (y_start == y_end)
    
    # If both input vectors are the same return False except for circle as input
    if len(start_vec) == len(end_vec):
        if np.array_equal(start_vec, end_vec):
            out = False
    
    # Check if start_vec is circle
    if start_vec[1] == 3:
        out = True
    
    return out
