"""
Module that contains wrapper for matplotlib for personal use

Methods
-------
plot_env(show, close, tight_layour, save_loc)
    enables easy use of plotting
rotate_legend_entries(ax, n=1):
    rotates order of legend entries
shift_legend_entries(legend, x_shift, y_shift)
    shift legend entries in legend
change_legend_entry(legend, text, index=0)
    change the label of a legend entry
"""
import matplotlib
import matplotlib.pyplot as plt
import matplotlib.text as mtext
from pathlib import Path
import numpy as np

special_orange = '#ff7c68'#ff9e75'
special_purple = '#7C68FF'#837aff'
special_green = '#14c2a5' #'#68ff7c'

def plot_env(show=False, 
             close=True, 
             tight_layout=False, 
             save_loc=None, 
             ax=None, 
             grid=False,
             grid_opacity=(0.5, 0.1),
             transform_axis=None):
    """
    a short wrapper to make it easier to plot special things often used
    and still keeping customizability

    Parameters
    ----------
    show: bool
        whether to show the figure at the beginning
    close: bool
        whether to close the figure at the and
    tight_layout: bool
        whether to use plt.tight_layout or not, can not be used together with scale_axis
    ax: plt.axis()
        ax that is returned by plt.subplots() to enable multiple plots
    transform_axis: tuple (x_shift, y_shift, x_scale, y_scale)
        Tuple that contains  x_shift, y_shift, x_scale, y_scale to transform axis
    save_loc: str, pathlib.Path, None
        location where to save the diagram. If None, nothing is saved
    """
    if tight_layout:
        plt.tight_layout()
    elif ax is not None and transform_axis is not None:
        x_shift, y_shift, x_scale, y_scale = transform_axis
        box = ax.get_position()
        ax.set_position([box.x0+x_shift, box.y0+y_shift, box.width*x_scale, box.height*y_scale])
    if save_loc is not None:
        plt.savefig(save_loc)
    if show:
        plt.show()
    if close:
        plt.close()
    if grid:
        if ax is not None:
            ax.grid(which='major', alpha=grid_opacity[0])
            ax.grid(which='minor', alpha=grid_opacity[1])
        else:
            plt.grid(which='major', alpha=grid_opacity[0])
            plt.grid(which='minor', alpha=grid_opacity[1])


def rotate_legend_entries(ax, n=1):
    """
    rotate the entries of the legend. 
    Simply plt.legend(*rotate_legend_entries(ax, n=2), ...)
    
    Parameters
    ----------
    ax: plt.axis()
        ax that is returned by plt.subplots() to enable multiple plots of IcH
    n: int
        number of permutations
    """
    handles, labels = ax.get_legend_handles_labels()
    # permuting the handles and labels lists
    return handles[-n:]+handles[:-n], labels[-n:]+labels[:-n]


def shift_legend_entries(legend, x_shift, y_shift):
    """
    horizontal and vertical shifting of the entries in the legend

    INFO: This does however not apply for the calculation of the 
    width of all entries. It is centered accordingly without this shift

    Parameters
    ----------
    legend: plt.legend()
        property that is returned by legend = plt.legend()
    x_shift: double
        horizontal shift
    y_shift: double
        vertical shift
    """

    for label in legend.texts:
        label.set_position((x_shift, y_shift))

def change_legend_entry(legend, text, index=0):
    """
    horizontal and vertical shifting of the entries in the legend

    Parameters
    ----------
    legend: plt.legend()
        property that is returned by legend = plt.legend()
        or ax.get_legend()
    text: str
        new label
    index: int
        index of change
    """
    legend.texts[index].set_text(text)
    
def images_to_video(data_dir: Path, save_path, fps=10):
    """
    creates a video from pictures in a directory

    Parameters
    ----------
    data_dir: str, pathlib.Path
        directory where the pictures are stored
    save_path: str, pathlib.Path
        path where to save the video
    fps: int
        frames per second
    """
    import cv2
    import os
    
    images = [img for img in os.listdir(data_dir) if img.endswith(".png")]
    frame = cv2.imread(os.path.join(data_dir, images[0]))
    height, width, _ = frame.shape

    video = cv2.VideoWriter(save_path, 0, fps, (width,height))

    for image in images:
        video.write(cv2.imread(os.path.join(data_dir, image)))

    cv2.destroyAllWindows()
    video.release()
    # os.replace(video_name, save_path)
    
# for ticks of pi

def multiple_formatter(denominator=2, number=np.pi, latex='\pi'):
    def gcd(a, b):
        while b:
            a, b = b, a%b
        return a
    def _multiple_formatter(x, pos):
        den = denominator
        num = int(np.rint(den*x/number))
        com = gcd(num,den)
        (num,den) = (int(num/com),int(den/com))
        if den==1:
            if num==0:
                return r'$0$'
            if num==1:
                return r'$%s$'%latex
            elif num==-1:
                return r'$-%s$'%latex
            else:
                return r'$%s%s$'%(num,latex)
        else:
            if num==1:
                return r'$\frac{%s}{%s}$'%(latex,den)
            elif num==-1:
                return r'$-\frac{%s}{%s}$'%(latex,den)
            else:
                return r'$\frac{%s%s}{%s}$'%(num,latex,den)
    return _multiple_formatter

class Multiple:
    def __init__(self, denominator=2, number=np.pi, latex='\pi'):
        self.denominator = denominator
        self.number = number
        self.latex = latex

    def locator(self):
        return plt.MultipleLocator(self.number / self.denominator)

    def formatter(self):
        return plt.FuncFormatter(multiple_formatter(self.denominator, self.number, self.latex))
    


class LegendTitle(object):
    def __init__(self, text_props=None):
        self.text_props = text_props or {}
        super(LegendTitle, self).__init__()

    def legend_artist(self, legend, orig_handle, fontsize, handlebox):
        x0, y0 = handlebox.xdescent, handlebox.ydescent
        title = mtext.Text(x0, y0,  orig_handle, usetex=True, **self.text_props)
        handlebox.add_artist(title)
        return title

def change_rc_file(file_name:str):

    rc_path = Path(matplotlib.get_configdir()) / file_name
    matplotlib.rc_file(rc_path)
    return rc_path