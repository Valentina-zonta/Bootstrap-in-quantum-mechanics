# File: anharmonic_oscillator_interactive.py

import numpy as np
from matplotlib import pyplot as plt
from ipywidgets import interact, interactive, fixed, interact_manual
import ipywidgets as widgets

def is_pos_def(x):
    """
    Checks if a matrix is strictly positive definite (all eigenvalues > 0).
    """
    return np.all(np.linalg.eigvals(x) > 0)

def plot_allowed_regions(nn, x2max, x2min, Emax, Emin, ste, gg=2):
    """
    Calculates and plots the allowed (E, <x^2>) regions for the 
    anharmonic oscillator (H = p^2/2 + x^2/2 + g*x^4).

    This function is intended to be called by ipywidgets.interact.

    Args:
        nn (int): The dimension (n) of the Hankel matrix.
        x2max (float): Max value for <x^2> axis.
        x2min (float): Min value for <x^2> axis.
        Emax (float): Max value for Energy (E) axis.
        Emin (float): Min value for Energy (E) axis.
        ste (int): Number of steps for the E and <x^2> grid.
        gg (float, optional): The coupling constant 'g'. Defaults to 2.
    """
    n = int(nn)
    g = float(gg)
    steps = int(ste)

    # --- 1. Setup Grid and Initial Moments ---
    
    # Create 1D parameter vectors
    param_x2 = np.linspace(x2min, x2max, steps)  # <x^2> values
    param_E = np.linspace(Emin, Emax, steps)   # Energy values

    # Create 2D grids for vectorized calculations
    x2, Eok = np.meshgrid(param_x2, param_E)

    # Calculate <x^4> from the Virial-like relation
    x4 = (Eok - 2 * x2) / (3 * g)

    # We need moments up to 2*(n-1)
    dim = 2 * (n - 1) + 1 
    
    # Create a 3D tensor to store moments for each (E, x2) grid point
    # Dimensions: (steps_E, steps_x2, num_moments)
    seq = np.zeros((steps, steps, dim))

    # Set initial conditions (even moments only, odd moments are 0)
    seq[:, :, 0] = 1.0  # <x^0> = 1
    seq[:, :, 2] = x2   # <x^2>
    seq[:, :, 4] = x4   # <x^4>

    # --- 2. Calculate Moments via Recursion ---
    
    # Loop over even moment indices, starting from i=3 (to calculate seq[:,:,6])
    for i in range(3, dim - 3, 2):
        # This is the recursion relation for the even moments <x^k>
        # It calculates <x^{i+3}> using <x^{i+1}>, <x^{i-1}>, and <x^{i-3}>
        # Note: The `i` in the formula (4*i, i*(i-1)...) refers to the moment order
        seq[:, :, i + 3] = (
            (4 * i * Eok * seq[:, :, i - 1]) +
            (i * (i - 1) * (i - 2) * seq[:, :, i - 3]) -
            (4 * (i + 1) * seq[:, :, i + 1])
        ) / (4 * g * (i + 2))

    # --- 3. Check Positive-Definite Condition ---
    
    m = np.zeros((n, n))  # Pre-allocate Hankel matrix
    
    fig = plt.figure(figsize=(10, 8))
    axes = fig.add_axes([0.1, 0.1, 0.8, 0.8])
    axes.set_xlim([Emin, Emax])
    axes.set_ylim([x2min, x2max])

    print("Calculating allowed regions...")
    
    # Loop over every point in the (E, <x^2>) grid
    for l in range(steps):  # Energy loop
        for i in range(steps):  # <x^2> loop
            
            # Build the Hankel matrix M[j, k] = <x^{2*(j+k)}>
            for j in range(n):
                for k in range(n):
                    # We use even moments: <x^{2j + 2k}>
                    m[j, k] = seq[l, i, 2 * (j + k)]
            
            # If the matrix is positive-definite, the point is allowed
            if is_pos_def(m):
                axes.scatter(Eok[l, i], x2[l, i], s=1, c='blue')

    axes.set_title(f"Allowed (E, <x^2>) Regions (g={g}, matrix_dim={n}, steps={steps})")
    axes.set_xlabel("Energy (E)")
    axes.set_ylabel("<$x^2$>")
    plt.show()

# --- How to Run This Script ---
if __name__ == "__main__":
    print("This script is designed for interactive use in a Jupyter Notebook.")
    print("To run it, open a Jupyter Notebook, paste this code in a cell,")
    print("and then run the following in a new cell:")
    print("\n")
    print("# --- Example code for a Jupyter Notebook cell ---")
    print("# from anharmonic_oscillator_interactive import plot_allowed_regions")
    print("# from ipywidgets import interact, widgets")
    print("# ")
    print("# interact(plot_allowed_regions,") 
    print("#     nn=widgets.IntSlider(min=2, max=10, step=1, value=4, description='Matrix Dim (n):'),")
    print("#     x2max=widgets.FloatSlider(min=0.1, max=2.0, step=0.1, value=1.0, description='<x^2> max:'),")
    print("#     x2min=widgets.FloatSlider(min=0.0, max=1.0, step=0.05, value=0.1, description='<x^2> min:'),")
    print("#     Emax=widgets.FloatSlider(min=0.5, max=5.0, step=0.1, value=2.0, description='E max:'),")
    print("#     Emin=widgets.FloatSlider(min=0.0, max=1.0, step=0.05, value=0.5, description='E min:'),")
    print("#     ste=widgets.IntSlider(min=50, max=200, step=10, value=100, description='Steps:'),")
    print("#     gg=widgets.FloatSlider(min=0.1, max=10.0, step=0.1, value=2.0, description='Coupling (g):')")
    print("# )")