import numpy as np

class KhapaevGeometry:
    """
    KhapaevGeometry class for storing and managing geometry in the form of points,
    allowing for easy output to Khapaev files via write_geometry()
    """
    
    def __init__(self, curr_conductor):
        """
        Constructor for KhapaevGeometry
        
        Parameters:
        -----------
        curr_conductor : int
            Current conductor index
        """
        self.geometry = None
        self.holes = np.empty((0, 6))  # Empty array with 6 columns
        self.Points = []
        self.currentConductor = curr_conductor
    
    def addPoint(self, point):
        """
        Add a point to the geometry
        
        Parameters:
        -----------
        point : list or array-like
            Point coordinates [x, y]
        
        Returns:
        --------
        index : int
            Index of the added point
        """
        self.Points.append([self.currentConductor, 0, list(point)])
        return len(self.Points)
    
    def addBow(self, start_point, bow_point):
        """
        Add a bow to the geometry
        
        Parameters:
        -----------
        start_point : list or array-like
            Starting point of the bow [x, y]
        bow_point : list or array-like
            Arc point of the bow [x, y]
        
        Returns:
        --------
        index : int
            Index of the added bow
        """
        self.Points.append([self.currentConductor, 2, list(start_point), list(bow_point)])
        return len(self.Points)
    
    def addTerminal(self, point, terminal_num):
        """
        Add a terminal to the geometry
        Note: This function is not properly implemented, lines work, but terminals are not recognized
        
        Parameters:
        -----------
        point : list or array-like
            Terminal point coordinates [x, y]
        terminal_num : int
            Terminal number
        
        Returns:
        --------
        index : int
            Index of the added terminal
        """
        self.Points.append([self.currentConductor, 0, list(point), "terminal", terminal_num])
        return len(self.Points)
    
    def addHole(self, center, radius, orientation):
        """
        Add a hole to the geometry
        
        Parameters:
        -----------
        center : list or array-like
            Center coordinates of the hole [x, y]
        radius : float
            Radius of the hole
        orientation : int
            Orientation of the hole
        """
        new_hole = np.array([self.currentConductor, 3, center[0], center[1], radius, orientation])
        self.holes = np.vstack([self.holes, new_hole])
    
    def setCurrentConductor(self, conductor):
        """
        Change the conductor assigned to all following points, bows and holes
        
        Parameters:
        -----------
        conductor : int
            Conductor index
        """
        self.currentConductor = conductor
    
    def setOffset(self, nc, offset):
        """
        Apply an offset to all points of conductor nc
        
        Parameters:
        -----------
        nc : int
            Conductor number
        offset : list or array-like
            Offset [x, y]
        """
        n = len(self.Points)
        if n >= 1:
            for i in range(n):
                # If it is the correct conductor
                if self.Points[i][0] == nc:
                    self.Points[i][2] = [self.Points[i][2][0] + offset[0], 
                                        self.Points[i][2][1] + offset[1]]
                    # If it is a bow
                    if len(self.Points[i]) == 4:
                        self.Points[i][3] = [self.Points[i][3][0] + offset[0],
                                            self.Points[i][3][1] + offset[1]]
    
    def calcGeometry(self, offset=None):
        """
        Calculate the geometry from the stored points
        
        Parameters:
        -----------
        offset : list or array-like, optional
            Global offset [x, y]. Default is [0, 0]
        """
        if offset is None:
            offset = [0, 0]
        
        offset_x = offset[0]
        offset_y = offset[1]
        
        n = len(self.Points)
        if n >= 1:
            self.geometry = np.zeros((n, 8))
            
            curr_cond = self.Points[0][0]
            startpoint_index = 0
            
            for i in range(n):
                j = i + 1
                
                if j >= n:
                    j = startpoint_index
                
                # Check for new conductor
                if self.Points[j][0] != curr_cond:
                    j = startpoint_index
                    startpoint_index = i + 1
                    curr_cond = self.Points[i + 1][0]
                
                # Differentiate geometries
                point_type = self.Points[i][1]
                
                if point_type == 0:  # Regular point
                    self.geometry[i, :] = [
                        self.Points[i][0],
                        self.Points[i][1],
                        self.Points[i][2][0] + offset_x,
                        self.Points[i][2][1] + offset_y,
                        self.Points[j][2][0] + offset_x,
                        self.Points[j][2][1] + offset_y,
                        np.nan,
                        np.nan
                    ]
                elif point_type == 2:  # Bow
                    self.geometry[i, :] = [
                        self.Points[i][0],
                        self.Points[i][1],
                        self.Points[i][2][0] + offset_x,
                        self.Points[i][2][1] + offset_y,
                        self.Points[i][3][0] + offset_x,
                        self.Points[i][3][1] + offset_y,
                        self.Points[j][2][0] + offset_x,
                        self.Points[j][2][1] + offset_y
                    ]
                else:
                    raise ValueError("Not a line or a bow, rest not implemented")

