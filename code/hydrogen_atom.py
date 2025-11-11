# File: hydrogen_atom.py

import numpy as np
import numpy.random as npr
from matplotlib import pyplot as plt

def is_pos_def(x):
    """
    Checks if a matrix is positive semi-definite (all eigenvalues >= 0).
    """
    eigvalues, _ = np.linalg.eig(x)
    return np.all(eigvalues >= 0)

def recursion(E, r_prev_2, r_prev_1, m):
    """
    Calculates the m-th moment <r^{m-1}> based on the recursion relation
    for the Hydrogen atom.
    
    Args:
        E (float): Energy level.
        r_prev_2 (float): Moment <r^{m-3}>.
        r_prev_1 (float): Moment <r^{m-2}>.
        m (int): The index of the moment to be calculated (m-1).
        
    Returns:
        float: The calculated moment <r^{m-1}>.
    """
    l = 3  # Orbital quantum number (hardcoded)
    
    # Recursion formula coefficients
    A = (m - 1) * (m * (m - 2) - 4 * l * (l + 1)) * r_prev_2
    A += 4 * (2 * m - 1) * r_prev_1
    
    # Returns <r^{m-1}>
    return -A / (8 * m * E)

def main():
    """
    Main function to find and plot allowed energies.
    """
    # --- Setup ---
    e_min = -0.032
    e_max = -0.031
    energies = np.linspace(e_min, e_max, 30000)  # Range of energies to scan
    dim = 20  # Dimension of the Henkel-like matrices
    
    # Initialize the sequence array to store moments for all energies
    # seq[j, i] will store the (i-1)-th moment for the j-th energy
    seq = np.zeros((len(energies), 2 * dim + 1))
    
    # Initial conditions for the recursion
    seq[:, 0] = -2 * energies  # <r^-1> = -2E (from Virial Theorem)
    seq[:, 1] = 1              # <r^0> = 1 (by normalization)
    
    # Pre-allocate matrices
    mat1 = np.zeros((dim, dim))
    mat2 = np.zeros((dim, dim))
    
    fig, axes = plt.subplots()
    axes.set_title("Allowed Energies for Hydrogen Atom")
    axes.set_xlabel("Energy")
    axes.set_ylabel("Allowed (1)")
    
    print(f"Scanning {len(energies)} energies from {e_min} to {e_max}...")
    
    found_count = 0
    
    # --- Main Loop ---
    for j in range(len(energies)):
        
        # 1. Generate the moment sequence for this energy E[j]
        for i in range(2, len(seq[0, :])):
            # seq[j, i] = <r^{i-1}>
            seq[j, i] = recursion(energies[j], seq[j, i - 2], seq[j, i - 1], i)
        
        # Get the vector of moments <r^k> for k >= 0
        vec = seq[j, 1:]
        
        # 2. Construct the two matrices
        for p in range(dim):
            for q in range(dim):
                # Note: This is a specific, normalized matrix, not a standard Henkel matrix
                mat1[p, q] = vec[p + q] / (vec[p + 1] * vec[1 + q])
                mat2[p, q] = vec[p + q + 1] / (vec[p + 2] * vec[2 + q])
        
        # 3. Check if both matrices are positive semi-definite
        if is_pos_def(mat1) and is_pos_def(mat2):
            print(f"Allowed energy found: {energies[j]:.48f}")
            axes.scatter(energies[j], 1, s=4, c="C0")
            found_count += 1
            
    print(f"Scan complete. Found {found_count} allowed energy points.")
    axes.set_xlim(e_min, -0.031)
    axes.set_ylim(0.5, 1.5) # Center the plot
    plt.show()

if __name__ == "__main__":
    main()