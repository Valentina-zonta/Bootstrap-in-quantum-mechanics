# Numerical Methods in Quantum Mechanics

This repository contains Python and Mathematica scripts for solving quantum mechanical systems, specifically the **Hydrogen Atom** and the **Anharmonic Oscillator**, using advanced numerical techniques.

## Project Overview

The primary approach used in the Python scripts is the **Moment Method**, a powerful but non-standard technique. Instead of directly solving the Schrödinger differential equation, this method leverages the properties of the system's moments (e.g., `<x^n>` or `<r^n>`).

The core principle is that a physically valid state's moment sequence must satisfy the positivity condition of one or more **Hankel matrices** (or related matrices) constructed from that sequence. By using recursion relations (derived from the Schrödinger equation) to generate the moments, we can scan parameters (like Energy) and find which values satisfy the positive-definite condition, thereby identifying the system's eigenvalues and properties.

A second approach, **Matrix Mechanics**, is used in the Mathematica script to solve the Anharmonic Oscillator by diagonalizing its Hamiltonian in a basis.

---

##  Code Descriptions

### 1. `hydrogen_atom.py` (Python)

This script calculates the allowed energy levels for the Hydrogen atom for a specific orbital quantum number (`l=3`, hardcoded in the script).

* **Method:** Moment Method
* **Logic:**
    1.  It scans a dense range of negative energy values (`energies`).
    2.  For each energy `E`, it generates the sequence of moments `<r^k>` using a specific recursion relation defined in the `recursion` function.
    3.  It constructs two special Hankel-like matrices (`mat1`, `mat2`) from this sequence of moments.
    4.  It checks if **both** matrices are positive semi-definite using the `is_pos_def` function (i.e., all eigenvalues are `> 0`).
    5.  If this condition is met, the energy `E` is considered a physically allowed eigenvalue and is printed to the console and plotted.

### 2. `anharmonic_oscillator.py` (Python)

This script maps the allowed regions for the anharmonic oscillator ($H = p^2/2 + x^2/2 + g \cdot x^4$) in the 2D parameter space of **(Energy, `<x^2>`)**.

* **Method:** Moment Method
* **Key Feature:** This script is designed for **interactive use** in a Jupyter Notebook or Google Colab, as it uses `ipywidgets`.
* **Logic:**
    1.  It creates a 2D grid by sampling a range of **Energies** (`Emin` to `Emax`) and **second moments** (`x2min` to `x2max`).
    2.  For *each point* on this grid, it generates a sequence of even moments (`<x^{2n}>`) using the appropriate recursion relation.
    3.  It builds a single Hankel matrix `m` from this sequence.
    4.  If the matrix `m` is positive-definite (`is_pos_def(m)`), the point `(E, <x^2>)` is considered "allowed" and is plotted on a 2D scatter plot.
    5.  The final plot shows the valid "islands" or regions where physical solutions can exist.

### 3. `anharmonic_oscillator_matrix.wls` (Mathematica)

This script solves for the energy eigenvalues of the anharmonic oscillator using a completely different and more standard approach: **Matrix Mechanics**.

* **Method:** Basis Set Diagonalization
* **Logic:**
    1.  It represents the Hamiltonian operator as a matrix in the basis of the *simple* harmonic oscillator (SHO).
    2.  `matzero`: Creates the diagonal matrix for the SHO Hamiltonian, $H_0$.
    3.  `ma`, `madaga`: Creates the matrix representations of the annihilation ($a$) and creation ($a^\dagger$) operators.
    4.  `X`: Constructs the position operator $X$ from $a + a^\dagger$.
    5.  `H[g]`: Constructs the full anharmonic Hamiltonian matrix $H = H_0 + g \cdot X^4$.
    6.  `Eigenvalues[H[g]]`: Numerically diagonalizes the final Hamiltonian matrix to find its eigenvalues, which are the energy levels of the anharmonic system.

---

## How to Run

### Python Scripts

You will need `numpy`, `matplotlib`, and `ipywidgets`.

```bash
pip install numpy matplotlib ipywidgets
