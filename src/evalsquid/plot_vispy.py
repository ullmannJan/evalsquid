from vispy.scene import LinePlot, SurfacePlot, SceneCanvas, ColorBarWidget
from vispy.scene.widgets import AxisWidget, Label
from vispy.app import run, use_app
from vispy import color
import numpy as np


class InteractivePlot(SceneCanvas):
    

    CANVAS_SHAPE = (800, 600)
    frame_x = 0
    frame_y = 0
    status = 0
    x_limits = None
    y_limits = None
    z_limits = None
    force_x_limits = False
    force_y_limits = False
    force_z_limits = False
    lines = dict()
    lines_data = dict()
    colors = ["red", "green", "blue", "orange", "purple", "brown", "pink", "gray"]
    colorbar = None
        
    def __init__(self, func=None) -> None:


        SceneCanvas.__init__(
            self,
            size=self.CANVAS_SHAPE,
            bgcolor="white",
        )

        self.unfreeze()
        self.grid = self.central_widget.add_grid(margin=0)
        self.func = func

        # Create a ViewBox and add it to the Grid
        self.diagram = self.grid.add_view(row=1, col=1, col_span=4, bgcolor="white", camera="panzoom")

        self.title_label = Label("Profile", color="black", font_size=8)
        self.title_label.height_max = 20
        self.grid.add_widget(self.title_label, row=0, col=1, col_span=4)

        # Create AxisWidget objects for the x and y axes and add them to the Grid
        self.x_axis = AxisWidget(
            orientation="bottom",
            axis_font_size=8,
            axis_label_margin=0,
            tick_label_margin=15,
            text_color="black",
        )
        self.x_axis.height_max = 30
        self.y_axis = AxisWidget(
            orientation="left",
            axis_font_size=8,
            axis_label_margin=0,
            tick_label_margin=5,
            text_color="black",
        )
        self.y_axis.width_max = 70
        self.grid.add_widget(self.x_axis, row=2, col=1, col_span=4)
        self.grid.add_widget(self.y_axis, row=1, col=0)

        # Link the axes to the ViewBox
        self.x_axis.link_view(self.diagram)
        self.y_axis.link_view(self.diagram)

        self.freeze()


    def on_key_press(self, event):
        modifiers = [key.name for key in event.modifiers]
        

        step_x = 0
        step_y = 0
        match event.key:
            case "Right":
                step_x = 1
            case "Left":
                step_x = -1
            case "Up":
                step_y = 1
            case "Down":
                step_y = -1
            case _:
                ## if key is a digit
                if event.key.name.isdigit():
                    # print(str(event.key.name))
                    old_status = self.status
                    self.status = int(event.key.name)
                    status = self.func(self)
                    if not status:
                        self.status = old_status
                return
            
        if "Control" in modifiers:
            step_x *= 10
            step_y *= 10
        if "Shift" in modifiers:
            step_x *= 20
            step_y *= 20
        
        self.frame_x += step_x
        self.frame_y += step_y
        status = self.func(self)
        if not status:
            self.frame_x -= step_x
            self.frame_y -= step_y
        
    def plot_line(self, key, x, y, 
             marker_size=0, color=None, **kwargs):
        
        if key in self.lines:
            self.lines[key].set_data((x, y), 
                                     marker_size=marker_size, 
                                     color=color,
                                     **kwargs)
        else:
            if color is None:
                color = self.colors[len(self.lines)]
            self.lines[key] = LinePlot((x, y), 
                                     marker_size=marker_size, 
                                     color=color,
                                     **kwargs)
            self.diagram.add(self.lines[key])
        
        self.lines_data[key] = (x, y)
        self.update_viewport()
        
    def add_colorbar(self, cmap="viridis"):
        self.colorbar = ColorBarWidget(cmap=cmap, orientation='right', clim=(0,1))
        self.grid.add_widget(self.colorbar, row=1, col=5)
    
    def plot_surface(self, key, x, y, z, cmap="viridis", shading=None, **kwargs):
        if self.lines.get(key) is None:
            self.lines[key] = SurfacePlot(x=x, y=y, z=z, shading=shading,
                                          **kwargs)
            self.diagram.add(self.lines[key])
            
        else:
            self.lines[key].set_data(x=x, y=y, z=z,
                                     **kwargs)
        self.lines_data[key] = (x, y, z)
        
        # colorbar
        if self.force_z_limits:
            cnorm = (z-self.z_limits[0]) / np.ptp(self.z_limits) 
            if self.colorbar is not None:
                self.colorbar.clim = self.z_limits
        else:
            cnorm = (z-np.min(z)) / np.ptp(z)
            if self.colorbar is not None:
                self.colorbar.clim = (np.min(z), np.max(z))
        c = color.get_colormap(cmap).map(cnorm)
        c.reshape(z.shape + (-1,))

        self.lines[key].mesh_data.set_vertex_colors(c)
        
        self.update_viewport()
        
    def update_viewport(self):
        
        self.update_limits()
                
        self.diagram.camera.set_range(x=self.x_limits, y=self.y_limits) 
        
        # self.x_axis.update()
        # self.y_axis.update()   
        
        
    def update_limits(self):
        
        if not self.lines:
            self.x_limits = None
            self.y_limits = None
            return
        
        x = []
        y = []
        for line in self.lines_data.values():
            x.append(np.min(line[0]))
            x.append(np.max(line[0]))
            y.append(np.min(line[1]))
            y.append(np.max(line[1]))
            
        if not self.force_x_limits:
            self.x_limits = (min(x), max(x))
        if not self.force_y_limits:
            self.y_limits = (min(y), max(y))
            

    def show(self):
        
        self.update_viewport()
        super().show()
        run()
        
    def set_xlim(self, min_val, max_val):
        self.x_limits = (min_val, max_val)
        self.force_x_limits = True
    
    def set_ylim(self, min_val, max_val):
        self.y_limits = (min_val, max_val)
        self.force_y_limits = True
        
    def set_zlim(self, min_val, max_val):
        self.z_limits = (min_val, max_val)
        self.force_z_limits = True