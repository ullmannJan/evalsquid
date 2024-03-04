from .constants import PHI_0

def effective_area(delta_B):
    return PHI_0 / delta_B


class mSQUID:
    def __init__(self, n_junctions):
        self.n_junctions = n_junctions

    def get_theoretical_displacement(self, a_2, beta_L):
        return 0.5 + a_2 * beta_L / self.n_junctions
