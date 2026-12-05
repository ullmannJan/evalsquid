import numpy as np
from evalsquid.khapaev.khapaev_geometry import KhapaevGeometry


def geometry_SOL_3line_bent_3cjj(conductor_index, dayem_um=0.04, Imod_um=0.1, sq_diameter_um=0.05, 
                                 linewidth_um=0.05, linewidth_top_um=0.025, 
                                 height_um=2.5, width_um=5.0, linepos_2=-0.5, 
                                 linepos_4=1.5, top_trench=True, top_trench_special=True, 
                                 top_trench_thin_length_um=0.05, top_trench_thin_width_um=0.025, 
<<<<<<< HEAD
                                 top_trench_thick_width_um=0.05, offset_x=0.0, offset_y=0.0,
                                 reduced_terminals=False):
=======
                                 top_trench_thick_width_um=0.05, offset_x=0.0, offset_y=0.0):
>>>>>>> 974f0842aad641ba5310071848047cb82bea789f
    """
    Calculates the geometry for a SQUID-on-Lever in the 3-line design
    
    Parameters:
    -----------
    conductor_index : int
        Conductor index
    dayem_um : float
        Dayem bridge dimension in micrometers
    Imod_um : float
        Modulation current dimension in micrometers
    sq_diameter_um : float
        SQUID diameter in micrometers
    linewidth_um : float
        Line width in micrometers
    linewidth_top_um : float
        Top line width in micrometers
    height_um : float
        Height in micrometers
    width_um : float
        Width in micrometers
    linepos_2 : float
        Position of line 2
    linepos_4 : float
        Position of line 4
    top_trench : bool
        Whether to include top trench
    top_trench_special : bool
        Whether to use special top trench
    top_trench_thin_length_um : float
        Thin length of top trench in micrometers
    top_trench_thin_width_um : float
        Thin width of top trench in micrometers
    top_trench_thick_width_um : float
        Thick width of top trench in micrometers
    offset_x : float
        X offset
    offset_y : float
        Y offset
<<<<<<< HEAD
    reduced_terminals : bool
        Whether to use reduced terminals
=======
>>>>>>> 974f0842aad641ba5310071848047cb82bea789f
    
    Returns:
    --------
    nc : int
        Number of conductors
    geometry : ndarray
        Geometry array
    holes : ndarray
        Holes array
    """
    
    # Number of conductors
    nc = 1
    
    ## Calculating needed parameters
    sq_radius_um = sq_diameter_um / 2
    
    # d_tip: dist. hole to tip
    d_tip = np.sqrt(2) * (sq_radius_um + Imod_um)
    
    # angles of trenches
    # phi_2 = np.arctan((linepos_2)/(height_um - d_tip))
    # phi_4 = np.arctan((linepos_4)/(height_um - d_tip))
    phi_2 = np.pi / 4
    phi_4 = np.pi / 4
    
    y_straight = 0 - sq_radius_um - dayem_um - (height_um - d_tip - sq_radius_um - dayem_um) / 15
    
    x_straight_2 = (y_straight) * np.tan(phi_2)
    x_straight_4 = -(y_straight) * np.tan(phi_4)
    
    phi_bot_2 = abs(np.arctan(abs(linepos_2 - x_straight_2) / (height_um - d_tip + y_straight)))
    phi_bot_4 = abs(np.arctan(abs(linepos_4 - x_straight_4) / (height_um - d_tip + y_straight)))
    
    # horizontal width of angled trenches
    scanwidth_2 = linewidth_top_um / abs(np.cos(phi_2))
    scanwidth_4 = linewidth_top_um / abs(np.cos(phi_4))
    
    y_scan_top_2 = linewidth_top_um / (2 * abs(np.sin(phi_2)))
    y_scan_top_4 = linewidth_top_um / (2 * abs(np.sin(phi_4)))
    
    scanwidth_bot_2 = linewidth_um / abs(np.cos(phi_bot_2))
    scanwidth_bot_4 = linewidth_um / abs(np.cos(phi_bot_4))
    
    # check if wide part is even needed
    y_2 = sq_radius_um + dayem_um + linewidth_top_um / 2 + top_trench_thin_length_um
    tip_cut_off_height_um = d_tip - height_um / width_um * 2 * top_trench_thin_width_um / 2
    if tip_cut_off_height_um < y_2:
        top_trench_special = 0
    
    # check if top_trench is different
    if not top_trench_special:
        top_trench_thick_width_um = top_trench_thin_width_um
    
    tip_cut_off_height_um = d_tip - height_um / width_um * 2 * top_trench_thick_width_um / 2
    
    ## Calculating Coordinates of points; 0=center of hole, then counter-clockwise from tip
    
    # holes
    x0 = 0
    y0 = 0
    
    # x coordinates
    x_2 = -top_trench_thin_width_um / 2
    x_1 = -top_trench_thick_width_um / 2
    x1 = -top_trench_thick_width_um / 2
    
    x2 = -width_um / 2  # left bottom
    x3 = linepos_2 - scanwidth_bot_2 / 2  # entry first trench
    
    x4 = -linewidth_top_um * .5 * np.cos(phi_2) - (sq_radius_um + dayem_um + linewidth_top_um * .5) * abs(np.sin(phi_2))
    x4_arc = -(sq_radius_um + dayem_um) * abs(np.sin(phi_2))
    x5 = linewidth_top_um * .5 * np.cos(phi_2) - (sq_radius_um + dayem_um + linewidth_top_um * .5) * abs(np.sin(phi_2))
    
    x6 = linepos_2 + scanwidth_bot_2 / 2  # exit first trench
    x7 = linepos_4 - scanwidth_bot_4 / 2  # entry second trench
    
    x8 = -linewidth_top_um * .5 * np.cos(phi_4) + (sq_radius_um + dayem_um + linewidth_top_um * .5) * abs(np.sin(phi_4))
    x8_arc = (sq_radius_um + dayem_um) * abs(np.sin(phi_4))
    x9 = linewidth_top_um * .5 * np.cos(phi_4) + (sq_radius_um + dayem_um + linewidth_top_um * .5) * abs(np.sin(phi_4))
    
    x10 = linepos_4 + scanwidth_bot_4 / 2  # exit second trench
    x11 = width_um / 2  # right bottom
    x12 = top_trench_thick_width_um / 2
    x13 = top_trench_thick_width_um / 2
    x14 = top_trench_thin_width_um / 2
    x15 = top_trench_thin_width_um / 2
    x15_arc = 0
    x16 = -linewidth_top_um / 2
    
    # y coordinates
    y_2 = sq_radius_um + dayem_um + linewidth_top_um / 2 + top_trench_thin_length_um
    y_1 = y_2 + (top_trench_thick_width_um - top_trench_thin_width_um) / 2
    y1 = tip_cut_off_height_um
    y2 = d_tip - height_um
    y3 = d_tip - height_um
    
    y4 = -(sq_radius_um + dayem_um + linewidth_top_um * .5) * abs(np.cos(phi_2)) + linewidth_top_um * .5 * abs(np.sin(phi_2))
    y4_arc = -(sq_radius_um + dayem_um) * abs(np.cos(phi_2))
    y5 = -(sq_radius_um + dayem_um + linewidth_top_um * .5) * abs(np.cos(phi_2)) - linewidth_top_um * .5 * abs(np.sin(phi_2))
    
    y6 = d_tip - height_um
    y7 = d_tip - height_um
    
    y8 = -(sq_radius_um + dayem_um + linewidth_top_um * .5) * np.cos(phi_4) - linewidth_top_um * .5 * np.sin(phi_4)
    y8_arc = -(sq_radius_um + dayem_um) * abs(np.cos(phi_4))
    y9 = -(sq_radius_um + dayem_um + linewidth_top_um * .5) * np.cos(phi_4) + linewidth_top_um * .5 * np.sin(phi_4)
    
    y10 = d_tip - height_um
    y11 = d_tip - height_um
    y12 = tip_cut_off_height_um
    y13 = y_1
    y14 = y_2
    y15 = sq_radius_um + dayem_um + linewidth_top_um / 2
    y15_arc = sq_radius_um + dayem_um
    y16 = sq_radius_um + dayem_um + linewidth_top_um / 2
    
    xbend_1 = (y_scan_top_2 - (-linepos_2 + .5 * scanwidth_bot_2) / abs(np.tan(phi_bot_2)) + (height_um - d_tip)) / (1 / abs(np.tan(phi_bot_2)) - 1 / abs(np.tan(phi_2)))
    ybend_1 = xbend_1 / abs(np.tan(phi_2)) + y_scan_top_2
    
    xbend_2 = (y_scan_top_2 - (-linepos_2 - .5 * scanwidth_bot_2) / np.tan(phi_bot_2) + (height_um - d_tip)) / (1 / np.tan(phi_bot_2) - 1 / np.tan(phi_2))
    ybend_2 = xbend_2 / np.tan(phi_2) - y_scan_top_2
    
    xbend_3 = (-y_scan_top_4 - (linepos_4 - .5 * scanwidth_bot_4) / np.tan(phi_bot_4) + (height_um - d_tip)) / (1 / np.tan(phi_4) - 1 / np.tan(phi_bot_4))
    ybend_3 = -xbend_3 / np.tan(phi_4) - y_scan_top_4
    
    xbend_4 = (y_scan_top_4 - (linepos_4 + .5 * scanwidth_bot_4) / np.tan(phi_bot_4) + (height_um - d_tip)) / (1 / np.tan(phi_4) - 1 / np.tan(phi_bot_4))
    ybend_4 = -xbend_4 / np.tan(phi_4) + y_scan_top_4
    
    xterminal_GND_l = (x3 - (x3 - x2) * .5) - width_um / 20
    yterminal_GND_l = y2
    
    xterminal_GND_r = (x3 - (x3 - x2) * .5) + width_um / 20
    yterminal_GND_r = y2
    
    xterminal_MOD_l = (x10 + (x11 - x10) * .5) - width_um / 20
    yterminal_MOD_l = y2
    
    xterminal_MOD_r = (x10 + (x11 - x10) * .5) + width_um / 20
    yterminal_MOD_r = y2
    
<<<<<<< HEAD
    x_reducedterminal = x2 * (d_tip - ybend_1) / (d_tip - y2)
    
    ## Points, geometry and hole
    P_2 = np.array([x_2, y_2])  # left thin part up
    P_1 = np.array([x_1, y_1])  # left thick part down
    P1 = np.array([x1, y1])  # left thick part up
    P2 = np.array([x2, y2])  # left lower corner
    Pterminal_GND_l = np.array([xterminal_GND_l, yterminal_GND_l])
    Pterminal_GND_r = np.array([xterminal_GND_r, yterminal_GND_r])
    P_reduced_corner = np.array([x_reducedterminal, ybend_1])
    P3 = np.array([x3, y3])
    Pbend1 = np.array([xbend_1, ybend_1])
    P4 = np.array([x4, y4])
    P4_arc = np.array([x4_arc, y4_arc])
    P5 = np.array([x5, y5])
    Pbend2 = np.array([xbend_2, ybend_2])
    P6 = np.array([x6, y6])
    P7 = np.array([x7, y7])
    Pbend3 = np.array([xbend_3, ybend_3])
    P8 = np.array([x8, y8])
    P8_arc = np.array([x8_arc, y8_arc])
    P9 = np.array([x9, y9])
    Pbend4 = np.array([xbend_4, ybend_4])
    P10 = np.array([x10, y10])
    Pterminal_MOD_l = np.array([xterminal_MOD_l, yterminal_MOD_l])
    Pterminal_MOD_r = np.array([xterminal_MOD_r, yterminal_MOD_r])
    P11 = np.array([x11, y11])  # right lower corner
    P12 = np.array([x12, y12])  # right thick part up (peak cut off)
    P13 = np.array([x13, y13])  # right thick part down
    P14 = np.array([x14, y14])  # right thin part up
    P15 = np.array([x15, y15])  # right thin part down
    P15_arc = np.array([x15_arc, y15_arc])  # tip of bow at junction end
    P16 = np.array([x16, y16])  # left thin part down
    P_reduced_corner_2 = np.array([-x_reducedterminal, ybend_1])
    P_tip = np.array([0, d_tip])  # tip of the cantilever
=======
    ## Points, geometry and hole
    P_2 = [x_2, y_2]  # left thin part up
    P_1 = [x_1, y_1]  # left thick part down
    P1 = [x1, y1]  # left thick part up
    P2 = [x2, y2]  # left lower corner
    Pterminal_GND_l = [xterminal_GND_l, yterminal_GND_l]
    Pterminal_GND_r = [xterminal_GND_r, yterminal_GND_r]
    P3 = [x3, y3]
    Pbend1 = [xbend_1, ybend_1]
    P4 = [x4, y4]
    P4_arc = [x4_arc, y4_arc]
    P5 = [x5, y5]
    Pbend2 = [xbend_2, ybend_2]
    P6 = [x6, y6]
    P7 = [x7, y7]
    Pbend3 = [xbend_3, ybend_3]
    P8 = [x8, y8]
    P8_arc = [x8_arc, y8_arc]
    P9 = [x9, y9]
    Pbend4 = [xbend_4, ybend_4]
    P10 = [x10, y10]
    Pterminal_MOD_l = [xterminal_MOD_l, yterminal_MOD_l]
    Pterminal_MOD_r = [xterminal_MOD_r, yterminal_MOD_r]
    P11 = [x11, y11]  # right lower corner
    P12 = [x12, y12]  # right thick part up (peak cut off)
    P13 = [x13, y13]  # right thick part down
    P14 = [x14, y14]  # right thin part up
    P15 = [x15, y15]  # right thin part down
    P15_arc = [x15_arc, y15_arc]  # tip of bow at junction end
    P16 = [x16, y16]  # left thin part down
    P_tip = [0, d_tip]  # tip of the cantilever
>>>>>>> 974f0842aad641ba5310071848047cb82bea789f
    
    layout = KhapaevGeometry(conductor_index)
    
    # if we want the third cjj
    if top_trench:
        # in case not the full height of the thin part is needed
        if y_2 < tip_cut_off_height_um:
<<<<<<< HEAD
            layout.addPoint(P_2)  # Top left corner of thin trench section (near junction)
        if top_trench_thick_width_um != top_trench_thin_width_um:
            if y_1 < y1:
                # add point for the lower left part of the thicker trench
                layout.addPoint(P_1)  # Transition point from thin to thick trench on left side
=======
            layout.addPoint(P_2)
        if top_trench_thick_width_um != top_trench_thin_width_um:
            if y_1 < y1:
                # add point for the lower left part of the thicker trench
                layout.addPoint(P_1)
>>>>>>> 974f0842aad641ba5310071848047cb82bea789f
            else:
                # in case the diagonals intersect before thick trench is completed
                # intersection of two diagonal lines at x_abc
                x_abc = (y_2 - d_tip - top_trench_thin_width_um / 2) / (height_um / width_um * 2 + 1)
<<<<<<< HEAD
                layout.addPoint([x_abc, height_um / width_um * 2 * x_abc + d_tip])  # Diagonal intersection point (left side)
        layout.addPoint(P1)  # Left edge of cantilever at peak cutoff height
    else:
        layout.addPoint(P_tip)  # Tip of the cantilever (when no top trench)  # Tip of the cantilever (when no top trench)
    
    if reduced_terminals:
        layout.addPoint(P_reduced_corner)  # Reduced terminal corner point
        layout.addPoint(P_reduced_corner + (P2 - P_reduced_corner)*0.5)  # Reduced terminal corner point
        layout.addPoint(P3 + (Pbend1 - P3)*0.5)  # Reduced terminal corner point
    else:
        layout.addPoint(P2)  # Bottom left corner of cantilever
        layout.addPoint(Pterminal_GND_l)  # Left edge of GND terminal (bottom)
        layout.addPoint(Pterminal_GND_r)  # Right edge of GND terminal (bottom)
        layout.addPoint(P3)  # Entry point to first (left) trench from bottom
    layout.addPoint(Pbend1)  # Bend point where left trench changes angle (outer edge)
    layout.addBow(P4, P4_arc)  # Curved section around left Dayem bridge (outer edge)
    layout.addPoint(P5)  # End of curved section around left Dayem bridge (inner edge)
    layout.addPoint(Pbend2)  # Bend point where left trench changes angle (inner edge)
    if reduced_terminals:
        layout.addPoint(Pbend2 + (P6 - Pbend2)*0.5)  # Reduced terminal corner point
        layout.addPoint(P7 + (Pbend3 - P7)*0.5)  # Reduced terminal corner point
    else:
        layout.addPoint(P6)  # Exit point from first (left) trench to bottom
        layout.addPoint(P7)  # Entry point to second (right) trench from bottom
    if xbend_3 > 0:
        layout.addPoint(Pbend3)  # Bend point where right trench changes angle (inner edge)
    layout.addBow(P8, P8_arc)  # Curved section around right Dayem bridge (inner edge)
    layout.addPoint(P9)  # End of curved section around right Dayem bridge (outer edge)
    if xbend_4 > 0:
        layout.addPoint(Pbend4)  # Bend point where right trench changes angle (outer edge)
    if reduced_terminals:
        layout.addPoint(Pbend4 + (P10 - Pbend4)*0.5)
        layout.addPoint(P11 + (P_reduced_corner_2-P11)*0.5)
        layout.addPoint(P_reduced_corner_2)
    else:
        layout.addPoint(P10)  # Exit point from second (right) trench to bottom
        layout.addPoint(Pterminal_MOD_l)  # Left edge of MOD terminal (bottom)
        layout.addPoint(Pterminal_MOD_r)  # Right edge of MOD terminal (bottom)
        layout.addPoint(P11)  # Bottom right corner of cantilever  # Bottom right corner of cantilever
    
    # if we want the third cjj
    if top_trench:
        layout.addPoint(P12)  # Right edge of cantilever at peak cutoff height
        if top_trench_thick_width_um != top_trench_thin_width_um:
            if y13 < y12:
                # add point for the lower right part of the thicker trench
                layout.addPoint(P13)  # Transition point from thick to thin trench on right side
=======
                layout.addPoint([x_abc, height_um / width_um * 2 * x_abc + d_tip])
        layout.addPoint(P1)
    else:
        layout.addPoint(P_tip)
    
    layout.addPoint(P2)
    layout.addPoint(Pterminal_GND_l)
    layout.addPoint(Pterminal_GND_r)
    layout.addPoint(P3)
    layout.addPoint(Pbend1)
    layout.addBow(P4, P4_arc)
    layout.addPoint(P5)
    layout.addPoint(Pbend2)
    layout.addPoint(P6)
    layout.addPoint(P7)
    if xbend_3 > 0:
        layout.addPoint(Pbend3)
    layout.addBow(P8, P8_arc)
    layout.addPoint(P9)
    if xbend_4 > 0:
        layout.addPoint(Pbend4)
    layout.addPoint(P10)
    layout.addPoint(Pterminal_MOD_l)
    layout.addPoint(Pterminal_MOD_r)
    layout.addPoint(P11)
    
    # if we want the third cjj
    if top_trench:
        layout.addPoint(P12)
        if top_trench_thick_width_um != top_trench_thin_width_um:
            if y13 < y12:
                # add point for the lower right part of the thicker trench
                layout.addPoint(P13)
>>>>>>> 974f0842aad641ba5310071848047cb82bea789f
            else:
                # in case the diagonals intersect before thick trench is completed
                # intersection of two diagonal lines at x_abc
                x_abc = -(y_2 - d_tip - top_trench_thin_width_um / 2) / (height_um / width_um * 2 + 1)
<<<<<<< HEAD
                layout.addPoint([x_abc, -height_um / width_um * 2 * x_abc + d_tip])  # Diagonal intersection point (right side)
        if y14 < tip_cut_off_height_um:
            layout.addPoint(P14)  # Top right corner of thin trench section (near junction)
        layout.addBow(P15, P15_arc)  # Curved section at top (around third junction at tip)
        layout.addPoint(P16)  # Top left corner of thin trench section (completing the loop)
=======
                layout.addPoint([x_abc, -height_um / width_um * 2 * x_abc + d_tip])
        if y14 < tip_cut_off_height_um:
            layout.addPoint(P14)
        layout.addBow(P15, P15_arc)
        layout.addPoint(P16)
>>>>>>> 974f0842aad641ba5310071848047cb82bea789f
    
    layout.calcGeometry([offset_x, offset_y])
    
    layout.addHole([x0, y0] + np.array([offset_x, offset_y]), sq_radius_um, -1)
    
    geometry = layout.geometry
    holes = layout.holes
    
    return geometry, holes
