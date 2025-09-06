'''
Created on Feb 13, 2025

@author: Nicholas Collins-Craft
'''
from dolfin import *
import numpy as np
from _operator import itemgetter
import warnings
import os
import csv
from mpi4py import MPI
from ffc.quadrature.deprecation import QuadratureRepresentationDeprecationWarning
from dolfin.cpp.io import HDF5File
from ngeoFE.feproblem import UserFEproblem, General_FEproblem_properties
from ngeoFE.fedefinitions import FEformulation
from ngeoFE.materials import UserJuliaMaterial
from ngeoFE import ngeo_parameters


warnings.simplefilter("ignore", QuadratureRepresentationDeprecationWarning)


class Cosserat1DFEformulation(FEformulation):
    '''
    Defines a user FE formulation
    '''
    def __init__(self):
        # Number of stress/deformation components
        self.p_nstr = 4
        # Integration order (which controls the number of Gauss points)
        self.ns = 2
        # Set the scaling factor for the deformation vector
        self.scale = 1
        # Set the target initial confining pressure
        self.p_target = 200.0  # MPa
        # Set the target average strain value
        self.shear_strain_target = 0.20  # 20% shear strain
        # Set the initial value of χ that we are using
        self.χ_nought = 0.5
    
    def generalized_epsilon(self, v):
        """
        Set user's generalized deformation vector
        """
        scale_u = self.scale**(-1)
        gde = [
            Dx(v[0], 0)*scale_u,                 # gamma_11
            v[2]*scale_u,                        # gamma_12
            Dx(v[1], 0)*scale_u - v[2]*scale_u,  # gamma_21
            Dx(v[2], 0)*scale_u,                 # kappa_31
            ]
        return as_vector(gde)
    
    def create_element(self, cell):
        """
        Set desired element
        """
        element1 = VectorElement("Lagrange", cell, degree=2, dim=2, quad_scheme="default")
        element2 = FiniteElement("Lagrange", cell, degree=1, quad_scheme="default")
        element = MixedElement([element1, element2])
        return element


class Cosserat1DFEproblem(UserFEproblem):
    """
    Defines a user FE problem for given FE formulation
    """
    def __init__(self, FEformulation, imp):
        self.description = "Example of 1D problem, Cosserat continuum with nonlinear Cosserat Breakage Mechanics material"
        self.problem_step = 0
        self.imp = imp  # Imperfection size in mm
        super().__init__(FEformulation)
    
    def set_general_properties(self):
        """
        Set here all the parameters of the problem, except material properties
        """
        self.genprops = General_FEproblem_properties()
        # Number of state variables
        self.genprops.p_nsvars = 211
    
    def create_mesh(self):
        """
        Set mesh and subdomains
        """
        self.w = 50.0
        self.nw = int(200)
        mesh = IntervalMesh(self.nw, -self.w/2., self.w/2.)
        cd = MeshFunction("size_t", mesh, mesh.topology().dim())
        fd = MeshFunction("size_t", mesh, mesh.topology().dim() - 1)
        return mesh, cd, fd
    

    class Imperfection(SubDomain):
        """
        Sets an imperfection
        """
        def __init__(self, imp):
            self.imp = imp
            SubDomain.__init__(self)
            
        def inside(self, x, on_boundary):
            if x[0] < -self.imp or x[0] > self.imp:
                return False
            else:
                return True


    def create_subdomains(self, mesh):
        """
        Create subdomains by marking regions
        """
        subdomains = MeshFunction("size_t", mesh, mesh.topology().dim())
        subdomains.set_all(0)  # Assigns material/props number 0 everywhere
        imperfection = self.Imperfection(self.imp)
        imperfection.mark(subdomains, 1)
        return subdomains


    class Boundary(SubDomain):
        def __init__(self, xyz, param):
            self.xyz = xyz
            self.param = param
            super().__init__()

        def inside(self, x, on_boundary):
            tol = DOLFIN_EPS
            return on_boundary and near(x[self.xyz], self.param)


    class Gauss_point_Query(SubDomain):
        def __init__(self, w, nw):
            self.w = w
            self.nw = nw
            super().__init__()
            
        def inside(self, x, on_boundary):
            return between(x[0], (-self.w/(self.nw), self.w/(self.nw)))


    def create_Gauss_point_query_domain(self, mesh):
        """
        Create subdomains by marking regions
        """
        GaussDomain = MeshFunction("size_t", mesh, mesh.topology().dim())
        GaussDomain.set_all(0)  # Assigns material/props number 0 everywhere
        GaussDomainQuery = self.Gauss_point_Query(self.w, self.nw)
        GaussDomainQuery.mark(GaussDomain, 1)
        return GaussDomain
    
    def mark_boundaries(self, boundaries):
        """
        Mark left and right boundary points
        """
        left0 = self.Boundary(0, -self.w/2.)
        left0.mark(boundaries, 1)
        right0 = self.Boundary(0, self.w/2.)
        right0.mark(boundaries, 2)
        return
  
    def set_initial_conditions(self):
        """
        Initialize state variables vector
        """
        # Read in the initial values of the svarsGP_t vector from a file. These will be ever so slightly wrong for the imperfection (the value of F and y will be slightly off), but otherwise they will be correct.
        tmp = np.zeros(self.genprops.p_nsvars)
        script_dir = os.path.dirname(os.path.abspath(__file__))
        project_root = os.path.dirname(os.path.dirname(script_dir))
        csv_filename = os.path.join(project_root, f"libplast_initial_values_zeta_0.5_chi_{Cosserat1DFEformulation().χ_nought}_p_initial_{Cosserat1DFEformulation().p_target}.csv")
        with open(csv_filename, 'r') as csvfile:
            # Read in the file, skipping the first row
            reader = csv.reader(csvfile, delimiter=',')
            # Skip the header row
            next(reader)
            # Read the values into the tmp array
            for i, row in enumerate(reader):
                if i < self.genprops.p_nsvars:
                    tmp[i] = float(row[0])
        self.feobj.svars2.interpolate(Constant(tmp))
        
        # Modify the stresses (for Paraview plotting purposes), noting that tension is positive
        tmp = np.zeros(4)
        tmp[0] = -1*Cosserat1DFEformulation().p_target  # Use current p_target value
        self.feobj.sigma2.interpolate(Constant(tmp))
        # Modify the generalised displacements (for Paraview)
        tmp = np.zeros(3)
        self.feobj.usol.interpolate(Constant(tmp))
        pass
        
    def set_bcs(self):
        """
        Set boundary conditions for the user problem / could be replaced by external mesher, e.g. Abaqus, Gmsh...
        """
        u_t = Cosserat1DFEformulation().shear_strain_target*2*self.w*Cosserat1DFEformulation().scale
        bcs = [
            [1, [0, [0, 0], 0.]],
            [1, [0, [0, 1], 0.]],
            [1, [0, [1], 0.]],
            [2, [3, [0, 0], -1*Cosserat1DFEformulation().p_target]],
            [2, [0, [0, 1], u_t]],
            [2, [0, [1], 0.]],
            ]
        return bcs

    def set_materials(self):
        """
        Create material objects and set material parameters
        """
        mats = []
        # Set the library name and parameters path to use the script directory
        script_dir = os.path.dirname(os.path.abspath(__file__))
        # load material #1
        env_lib = ngeo_parameters.env_lib
        umat_lib_path = ngeo_parameters.umat_lib_path
        # First the normal material
        umat_lib = os.path.join(script_dir, "libplast_Cosserat3D-nonlinear-Breakage")
        umat_parameters = os.path.join(script_dir, "libplast_Cosserat3D-nonlinear-Breakage_material-parameters")
        umat_id = 1
        self.set_material_1_properties()
        mat1 = UserJuliaMaterial(env_lib, umat_lib, 1, umat_parameters, umat_id)
        mat1.props = []
        mats.append(mat1)
        # Then the imperfection material
        self.set_material_2_properties()
        mat2 = UserJuliaMaterial(env_lib, umat_lib, 2, umat_parameters, umat_id)
        mat2.props = []
        mats.append(mat2)
        return mats
    
    def set_material_1_properties(self):
        """
        Sets material parameters. Because this is a Julia material model, this function has to be called *before* the set materials function because it needs to write the properties to a file that the Julia material model can read.
        """
        # Set the parameters and initial values that we will vary
        B_nought = 0.0
        χ_nought = Cosserat1DFEformulation().χ_nought

        # Set the the grain size distribution parameters
        dmin = 0.001  # Minimum grain size
        α = 2.6  # Power law term (between 2 and 3) for the ultimate grain size distribution
        dmax = 0.5  # Maximum grain size

        # Set the quantities we require to calculate the minimum and maximum solid fractions
        α_upper = 0.2  # Leading term for the upper bound of the solid fraction
        α_lower = 0.25 # Leading term for the lower bound of the solid fraction
        u_index = 0.12 # Index for the upper bound of the solid fraction
        l_index = 0.16  # Index for the lower bound of the solid fraction

        # Calculate φ_nought with the intended values of the solid fraction
        φmin_nought = 1 - α_lower*((1 - B_nought)**l_index)*exp(-l_index*B_nought)
        φmax_nought = 1 - α_upper*((1 - B_nought)**u_index)*exp(-u_index*B_nought)
        φ_nought = χ_nought*(φmax_nought - φmin_nought) + φmin_nought
        T_nought = (1 - φ_nought)**(-5)  # Initial tortuosity

        # Set the density parameter
        ρ_s_star = 2.01*(10**(-3))/0.76  # Unstressed solid grain density (g/mm^3). Taken from Noël et al. (2021) bulk density divided by their reported solid fraction.

        # Set the mechanical material values
        n_index = 3.0  # Index of nonlinearity in the solid fraction
        K_bar = 8.5E3/(0.76**n_index)  # Nonlinear bulk stiffness (MPa)
        G_bar = 6.9E3/(0.76**n_index)  # Nonlinear shear stiffness (MPa)
        g1 = 8/9.  # First 3D Cosserat kinematic model parameter
        g2 = -2/9.  # Second 3D Cosserat kinematic model parameter
        g3 = 8/9.  # Third 3D Cosserat kinematic model parameter
        g4 = -2/9.  # Fourth 3D Cosserat kinematic model parameter
        h1 = 6/5.  # First 3D Cosserat kinematic model parameter
        h2 = 3/10.  # Second 3D Cosserat kinematic model parameter
        h3 = 6/5.  # Third 3D Cosserat kinematic model parameter
        h4 = 3/10.  # Fourth 3D Cosserat kinematic model parameter
        Ec = 3.32  # Grain crushing strength (MPa)
        varφ = 0.583  # Critical state line slope in the p-q plane
        c = 21.5  # Cohesion (MPa)
        ζ = 0.5  # Dilation potential

        # Set the numerical tolerance of the Newton-Raphson method
        ABSTOL = 1.e-8  # Absolute tolerance
        RELTOL = 1.e-8  # Relative tolerance
        # Set the maximum number of iterations for the Newton-Raphson method
        MAXITERS = 100

        # Choose whether we add elasticity to the consistent tangent operator, and how much if so
        elasticity = "true"  # This is a string, so it can be "true" or "false"
        elasticity_factor = 0.1

        # Get the parameters that are calculated from the gsd parameters
        θ_γ = 1 - ((3 - α)/(5 - α))*((1 - (dmin/dmax)**(5 - α))/(1 - (dmin/dmax)**(3 - α)))  # Grain size parameter for the strains
        θ_κ = 1 - ((3 - α)/(7 - α))*((1 - (dmin/dmax)**(7 - α))/(1 - (dmin/dmax)**(3 - α)))  # Grain size parameter for the curvatures
        d_Hu = (((3 - α)/(2 - α))*((dmax**(2 - α) - dmin**(2 - α))/(dmax**(3 - α) - dmin**(3 - α))))**(-1)  # Harmonic mean grain size of the ultimate distribution

        # Get the mechanical parameters that are calculated from K_bar and G_bar
        L_bar = 0.000001  # Cosserat torsional stiffness (zero, but given a small value for numerical reasons)
        Gc_bar = 3*G_bar/(2*(h1 - h2))  # First Cosserat shear stiffness (MPa)
        H_bar = 3*G_bar/(2*(h3 + h4))  # Second Cosserat shear stiffness (MPa)
        Hc_bar = 3*G_bar/(2*(h3 - h4))  # Third Cosserat shear stiffness (MPa)


        # Now, we write the material parameters that the integration model needs (which is not all of them) to a file that the Julia material model can read
        material_properties = """const dmax::Float64 = """ + str(dmax) + """\nconst α_upper::Float64 = """ + str(α_upper) + """\nconst α_lower::Float64 = """ + str(α_lower) + """\nconst u_index::Float64 = """ + str(u_index) + """\nconst l_index::Float64 = """ + str(l_index) + """\nconst K_bar::Float64 = """ + str(K_bar) + """\nconst G_bar::Float64 = """ + str(G_bar) + """\nconst Gc_bar::Float64 = """ + str(Gc_bar) + """\nconst L_bar::Float64 = """ + str(L_bar) + """\nconst H_bar::Float64 = """ + str(H_bar) + """\nconst Hc_bar::Float64 = """ + str(Hc_bar) + """\nconst θ_γ::Float64 = """ + str(θ_γ) + """\nconst θ_κ::Float64 = """ + str(θ_κ) + """\nconst g1::Float64 = """ + str(g1) + """\nconst g2::Float64 = """ + str(g2) + """\nconst g3::Float64 = """ + str(g3) + """\nconst g4::Float64 = """ + str(g4) + """\nconst h1::Float64 = """ + str(h1) + """\nconst h2::Float64 = """ + str(h2) + """\nconst h3::Float64 = """ + str(h3) + """\nconst h4::Float64 = """ + str(h4) + """\nconst ρ_s_star::Float64 = """ + str(ρ_s_star) + """\nconst n_index::Float64 = """ + str(n_index) + """\nconst Ec::Float64 = """ + str(Ec) + """\nconst varφ::Float64 = """ + str(varφ) + """\nconst c::Float64 = """ + str(c) + """\nconst ζ::Float64 = """ + str(ζ) + """\nconst d_Hu::Float64 = """ + str(d_Hu) + """\nconst φ_nought::Float64 = """ + str(φ_nought) + """\nconst T_nought::Float64 = """ + str(T_nought) + """\nconst ABSTOL = """ + str(ABSTOL) + """\nconst RELTOL = """ + str(RELTOL) + """\nconst MAXITERS = """ + str(MAXITERS) + """\nconst elasticity::Bool = """ + elasticity + """\nconst elasticity_factor::Float64 = """ + str(elasticity_factor)
        # Get the directory where this script file is located and build absolute path
        script_dir = os.path.dirname(os.path.abspath(__file__))
        filepath = os.path.join(script_dir, 'libplast_Cosserat3D-nonlinear-Breakage_material-parameters_1.jl')
        # Write the material properties to the file
        with open(filepath, 'w', encoding="utf-8") as f:
            f.write(material_properties)
        return
    
    def set_material_2_properties(self):
        """
        Sets material parameters for the imperfection. Because this is a Julia material model, this function has to be called *before* the set materials function because it needs to write the properties to a file that the Julia material model can read.
        """
        # Set the parameters and initial values that we will vary
        B_nought = 0.0
        χ_nought = Cosserat1DFEformulation().χ_nought

        # Set the the grain size distribution parameters
        dmin = 0.001  # Minimum grain size
        α = 2.6  # Power law term (between 2 and 3) for the ultimate grain size distribution
        dmax = 0.5  # Maximum grain size

        # Set the quantities we require to calculate the minimum and maximum solid fractions
        α_upper = 0.2  # Leading term for the upper bound of the solid fraction
        α_lower = 0.25 # Leading term for the lower bound of the solid fraction
        u_index = 0.12 # Index for the upper bound of the solid fraction
        l_index = 0.16  # Index for the lower bound of the solid fraction

        # Calculate φ_nought with the intended values of the solid fraction
        φmin_nought = 1 - α_lower*((1 - B_nought)**l_index)*exp(-l_index*B_nought)
        φmax_nought = 1 - α_upper*((1 - B_nought)**u_index)*exp(-u_index*B_nought)
        φ_nought = χ_nought*(φmax_nought - φmin_nought) + φmin_nought
        T_nought = (1 - φ_nought)**(-5)  # Initial tortuosity

        # Set the density parameter
        ρ_s_star = 2.01*(10**(-3))/0.76  # Unstressed solid grain density (g/mm^3). Taken from Noël et al. (2021) bulk density divided by their reported solid fraction.

        # Set the mechanical material values
        n_index = 3.0  # Index of nonlinearity in the solid fraction
        K_bar = 8.5E3/(0.76**n_index)  # Nonlinear bulk stiffness (MPa)
        G_bar = 6.9E3/(0.76**n_index)  # Nonlinear shear stiffness (MPa)
        g1 = 8/9.  # First 3D Cosserat kinematic model parameter
        g2 = -2/9.  # Second 3D Cosserat kinematic model parameter
        g3 = 8/9.  # Third 3D Cosserat kinematic model parameter
        g4 = -2/9.  # Fourth 3D Cosserat kinematic model parameter
        h1 = 6/5.  # First 3D Cosserat kinematic model parameter
        h2 = 3/10.  # Second 3D Cosserat kinematic model parameter
        h3 = 6/5.  # Third 3D Cosserat kinematic model parameter
        h4 = 3/10.  # Fourth 3D Cosserat kinematic model parameter
        Ec = 3.32*0.95  # Grain crushing strength (MPa), with a 5% reduction to account for the imperfection
        varφ = 0.583  # Critical state line slope in the p-q plane
        c = 21.5  # Cohesion (MPa)
        ζ = 0.5  # Dilation potential

        # Set the numerical tolerance of the Newton-Raphson method
        ABSTOL = 1.e-8  # Absolute tolerance
        RELTOL = 1.e-8  # Relative tolerance
        # Set the maximum number of iterations for the Newton-Raphson method
        MAXITERS = 100

        # Choose whether we add elasticity to the consistent tangent operator, and how much if so
        elasticity = "true"  # This is a string, so it can be "true" or "false"
        elasticity_factor = 0.1

        # Get the parameters that are calculated from the gsd parameters
        θ_γ = 1 - ((3 - α)/(5 - α))*((1 - (dmin/dmax)**(5 - α))/(1 - (dmin/dmax)**(3 - α)))  # Grain size parameter for the strains
        θ_κ = 1 - ((3 - α)/(7 - α))*((1 - (dmin/dmax)**(7 - α))/(1 - (dmin/dmax)**(3 - α)))  # Grain size parameter for the curvatures
        d_Hu = (((3 - α)/(2 - α))*((dmax**(2 - α) - dmin**(2 - α))/(dmax**(3 - α) - dmin**(3 - α))))**(-1)  # Harmonic mean grain size of the ultimate distribution

        # Get the mechanical parameters that are calculated from K_bar and G_bar
        L_bar = 0.000001  # Cosserat torsional stiffness (zero, but given a small value for numerical reasons)
        Gc_bar = 3*G_bar/(2*(h1 - h2))  # First Cosserat shear stiffness (MPa)
        H_bar = 3*G_bar/(2*(h3 + h4))  # Second Cosserat shear stiffness (MPa)
        Hc_bar = 3*G_bar/(2*(h3 - h4))  # Third Cosserat shear stiffness (MPa)


        # Now, we write the material parameters that the integration model needs (which is not all of them) to a file that the Julia material model can read
        material_properties = """const dmax::Float64 = """ + str(dmax) + """\nconst α_upper::Float64 = """ + str(α_upper) + """\nconst α_lower::Float64 = """ + str(α_lower) + """\nconst u_index::Float64 = """ + str(u_index) + """\nconst l_index::Float64 = """ + str(l_index) + """\nconst K_bar::Float64 = """ + str(K_bar) + """\nconst G_bar::Float64 = """ + str(G_bar) + """\nconst Gc_bar::Float64 = """ + str(Gc_bar) + """\nconst L_bar::Float64 = """ + str(L_bar) + """\nconst H_bar::Float64 = """ + str(H_bar) + """\nconst Hc_bar::Float64 = """ + str(Hc_bar) + """\nconst θ_γ::Float64 = """ + str(θ_γ) + """\nconst θ_κ::Float64 = """ + str(θ_κ) + """\nconst g1::Float64 = """ + str(g1) + """\nconst g2::Float64 = """ + str(g2) + """\nconst g3::Float64 = """ + str(g3) + """\nconst g4::Float64 = """ + str(g4) + """\nconst h1::Float64 = """ + str(h1) + """\nconst h2::Float64 = """ + str(h2) + """\nconst h3::Float64 = """ + str(h3) + """\nconst h4::Float64 = """ + str(h4) + """\nconst ρ_s_star::Float64 = """ + str(ρ_s_star) + """\nconst n_index::Float64 = """ + str(n_index) + """\nconst Ec::Float64 = """ + str(Ec) + """\nconst varφ::Float64 = """ + str(varφ) + """\nconst c::Float64 = """ + str(c) + """\nconst ζ::Float64 = """ + str(ζ) + """\nconst d_Hu::Float64 = """ + str(d_Hu) + """\nconst φ_nought::Float64 = """ + str(φ_nought) + """\nconst T_nought::Float64 = """ + str(T_nought) + """\nconst ABSTOL = """ + str(ABSTOL) + """\nconst RELTOL = """ + str(RELTOL) + """\nconst MAXITERS = """ + str(MAXITERS) + """\nconst elasticity::Bool = """ + elasticity + """\nconst elasticity_factor::Float64 = """ + str(elasticity_factor)
        # Get the directory where this script file is located and build absolute path
        script_dir = os.path.dirname(os.path.abspath(__file__))
        filepath = os.path.join(script_dir, 'libplast_Cosserat3D-nonlinear-Breakage_material-parameters_2.jl')
        # Write the material properties to the file
        with open(filepath, 'w', encoding="utf-8") as f:
            f.write(material_properties)
        return

    def give_me_solver_params(self, scale_t=1.):
        self.scale_t = scale_t
        self.slv.incmodulo = 1
        self.slv.dtmax = 1.0*self.scale_t
        self.slv.tmax = 1.*scale_t
        self.slv.nincmax = 50000
        self.slv.nitermax = 200
        self.slv.convergence_tol = 0.01  # 10**-6 is the default value, we scale it with the number of elements because as far as I can tell, there is no scaling in the Numerical Geolab code that would do this (or similar) automatically
        self.slv.removezerolines = False
            
    def run_analysis_procedure(self, save_data_path):
        # Generate filename based on current parameter values
        χ_str = format_χ_str(Cosserat1DFEformulation().χ_nought)
        p_str = str(int(Cosserat1DFEformulation().p_target))
        saveto = save_data_path + f"constant_confining_stress_zeta_0_5_chi_{χ_str}_p_{p_str}.xdmf"
        self.problem_step = 0
        self.bcs = self.set_bcs()
        scale_t = self.scale_t
        self.slv.dtmax = 0.005*scale_t
        self.slv.dt = self.slv.dtmax
        self.slv.tmax = 1
        self.feobj.symbolic_bcs = sorted(self.set_bcs(), key=itemgetter(1))
        self.feobj.initBCs()
        converged = self.solve(saveto, summary=True)
        return converged


def format_χ_str(χ_value):
    """
    Format χ value for filename string with appropriate decimal places
    """
    if χ_value in [0.0, 0.5, 1.0]:
        return f"{χ_value:.1f}".replace('.', '_')
    else:
        return f"{χ_value:.2f}".replace('.', '_')
    

# Get the directory where this script file is located and build absolute path
script_dir = os.path.dirname(os.path.abspath(__file__))
project_root = os.path.dirname(os.path.dirname(script_dir))  # Go up two levels from model_codes/FEM
save_data_path_base = os.path.join(project_root, "data", "FEM", "auto_test", "constant_confining_stress", "")

# Ensure the directory exists
os.makedirs(save_data_path_base, exist_ok=True)
notfirsttime = True

# First loop: varying p_target with χ_nought = 0.5
χ_nought_fixed = 0.5
p_target_values = [100, 150, 200, 250, 300]

print("Starting p_target variation simulations...")
for p_target in p_target_values:
    print(f"Running simulation with p_target = {p_target}, χ_nought = {χ_nought_fixed}")
    
    # Create FE formulation with updated parameters
    my_FEformulation = Cosserat1DFEformulation()
    my_FEformulation.p_target = float(p_target)
    my_FEformulation.χ_nought = χ_nought_fixed
    
    # Create FE problem
    imperfection_size = 1.0
    my_FEproblem = Cosserat1DFEproblem(my_FEformulation, imperfection_size)
    my_FEproblem.give_me_solver_params(scale_t=1.)
    
    # Set appropriate save path
    save_data_path = save_data_path_base + f"constant_confining_stress_zeta_0_5_chi_0_5_p_{p_target}/"
    
    # Run simulation
    converged = my_FEproblem.run_analysis_procedure(save_data_path)
    print(f"p_target = {p_target}: converged = {converged}")
    
    # Clean up files after each simulation
    comm = MPI.COMM_WORLD
    rank = comm.Get_rank()
    if rank == 0:
        for file_suffix in ['_1.jl', '_2.jl', '_material-parameters_1.jl', '_material-parameters_2.jl']:
            filename = f'libplast_Cosserat3D-nonlinear-Breakage{file_suffix}'
            if os.path.exists(filename):
                os.remove(filename)
    comm.Barrier()

# Second loop: varying χ_nought with p_target = 200
p_target_fixed = 200
χ_nought_values = [0.0, 0.25, 0.5, 0.75, 1.0]

print("Starting χ_nought variation simulations...")
for χ_nought in χ_nought_values:
    print(f"Running simulation with p_target = {p_target_fixed}, χ_nought = {χ_nought}")
    
    # Create FE formulation with updated parameters
    my_FEformulation = Cosserat1DFEformulation()
    my_FEformulation.p_target = float(p_target_fixed)
    my_FEformulation.χ_nought = χ_nought
    
    # Create FE problem
    imperfection_size = 1.0
    my_FEproblem = Cosserat1DFEproblem(my_FEformulation, imperfection_size)
    my_FEproblem.give_me_solver_params(scale_t=1.)
    
    # Set appropriate save path
    χ_str = format_χ_str(χ_nought)
    save_data_path = save_data_path_base + f"constant_confining_stress_zeta_0_5_chi_{χ_str}_p_200/"
    
    # Run simulation
    converged = my_FEproblem.run_analysis_procedure(save_data_path)
    print(f"χ_nought = {χ_nought}: converged = {converged}")
    
    # Clean up files after each simulation
    comm = MPI.COMM_WORLD
    rank = comm.Get_rank()
    if rank == 0:
        for file_suffix in ['_1.jl', '_2.jl', '_material-parameters_1.jl', '_material-parameters_2.jl']:
            filename = f'libplast_Cosserat3D-nonlinear-Breakage{file_suffix}'
            if os.path.exists(filename):
                os.remove(filename)
    comm.Barrier()

print("All simulations completed.")
