# -*- coding: utf-8 -*-
from dolfin import *
import numpy as np
import os
import sys
from operator import itemgetter
import warnings
from ffc.quadrature.deprecation import QuadratureRepresentationDeprecationWarning
from dolfin.cpp.io import HDF5File
sys.path.append(os.path.join(os.path.dirname(__file__), '../../numerical_geolab/Numerical_Geolab/'))
from ngeoFE.feproblem import UserFEproblem, General_FEproblem_properties
from ngeoFE.fedefinitions import FEformulation
from ngeoFE.materials2 import UserJuliaMaterial


warnings.simplefilter("once", QuadratureRepresentationDeprecationWarning)


class Cosserat1DFEformulation(FEformulation):
    '''
    Defines a user FE formulation
    '''
    def __init__(self):
        # Number of stress/deformation components
        self.p_nstr = 4
        # Number of Gauss points. We only need one Gauss point for this problem because we only want to inspect the behaviour at one point
        self.ns = 1

    def generalised_epsilon(self, v):
        """
        Set user's generalised deformation vector
        """
        gde = [
            Dx(v[0], 0),           # gamma_11
            v[2],                  # gamma_12
            (Dx(v[1], 0) - v[2]),  # gamma_21
            Dx(v[2], 0)            # kappa_31
            ]
        return as_vector(gde)

    def create_element(self, cell):
        """
        Set desired element
        """
        self.degree = 1
        # Defines a Lagrangian FE of degree 1 for the displacements
        element_disp = VectorElement("Lagrange", cell, degree=self.degree, dim=2)
        # Defines a Lagrangian FE of degree 1 for the rotations
        element_rot = FiniteElement("Lagrange", cell, degree=self.degree)
        # Creates a mixed element for Cosserat medium
        element = MixedElement([element_disp, element_rot])
        return element


class CosseratBKG1DFEproblem(UserFEproblem):
    """
    Defines a user FE problem for given FE formulation
    """
    def __init__(self, FEformulation):
        self.description = "Example of a 1D shearing problem in the Cosserat continuum with a nonlinear Breakage Mechanics model"
        self.problem_step = 0
        self.Normal_loading_eff = -600./3
        super().__init__(FEformulation)

    def set_general_properties(self):
        """
        Set here all the parameters of the problem, except material properties
        """
        self.genprops = General_FEproblem_properties()
        # Number of state variables that go in the svars vector
        self.genprops.p_nsvars = 151
        
    def create_mesh(self):
        """
        Set mesh and subdomains
        """
        self.w = 1.
        self.nw = int(1)
        mesh = IntervalMesh(self.nw, -self.w/2., self.w/2.)
        cd = MeshFunction("size_t", mesh, mesh.topology().dim())
        fd = MeshFunction("size_t", mesh, mesh.topology().dim() - 1)
        return mesh, cd, fd
    
    def create_subdomains(self, mesh):
        """
        Create subdomains by marking regions
        """
        subdomains = MeshFunction("size_t", mesh, mesh.topology().dim())
        # Assign material/props number 0 everywhere
        subdomains.set_all(0)
        return subdomains


    class Boundary(SubDomain):
        def __init__(self, xyz, param):
            self.xyz = xyz
            self.param = param
            super().__init__()

        def inside(self, x, on_boundary):
            tol = DOLFIN_EPS
            return on_boundary and near(x[self.xyz], self.param)  


    class Gauss_point_Querry(SubDomain):
        def __init__(self, w, nw):
            self.w = w
            self.nw = nw
            super().__init__()
            
        def inside(self, x, on_boundary):
            return between(x[0], (-self.w/(self.nw), self.w/(self.nw)))


    def create_Gauss_point_querry_domain(self, mesh):
        """
        Create subdomains by marking regions
        """
        GaussDomain = MeshFunction("size_t", mesh, mesh.topology().dim())
        GaussDomain.set_all(0)  # Assigns material/props number 0 everywhere
        GaussDomainQuerry = self.Gauss_point_Querry(self.w, self.nw)
        GaussDomainQuerry.mark(GaussDomain, 1)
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
        # Modify the state variables (corresponding to the stresses)
        tmp = np.zeros(self.genprops.p_nsvars)
        # Put initial elastic strains into the current state variables on the 11, 22 and 33 entries (the 24th, 28th and 32nd entries in the state variables vector), and insert the corresponding stresses too. All indices are offset by 1 to account for the fact that Python is 0-indexed but the material model is written in Julia, which is 1-indexed. We create a temporary array to hold the values of the state variables, and then interpolate them into the state variables vector.
        tmp[24 - 1] = 0.0025
        tmp[28 - 1] = 0.0025
        tmp[32 - 1] = 0.0025
        tmp[90 - 1] = 0.0025*13833.0
        tmp[94 - 1] = 0.0025*13833.0
        tmp[98 - 1] = 0.0025*13833.0
        # Make the interpolation of the state variables so that they are constants across the domain
        self.feobj.svars2.interpolate(Constant(tmp))

        # Now we apply a similar principle to modify the special stress vector that only contains the stresses that correspond to the generalised deformation vector entries. This is mostly for the benefit of Paraview
        tmp2 = np.zeros(4)
        tmp2[1 - 1] = tmp[90 - 1]
        self.feobj.sigma2.interpolate(Constant(tmp2))

        # We also need to set the displacement field to zero (I think this is what's being done here, but I'm not 100% sure)
        tmp = np.zeros(3)
        self.feobj.usol.interpolate(Constant(tmp))
        pass

    def set_bcs(self):
        """
        Set boundary conditions for the user problem. These take the structure
        [region_id, [bc_type, [dof], value]], where region_id is the label we gave
        the boundary in the mark_boundaries() function (1 or 2 in this case),
        bc_type is one of Dirichlet (0), Neumann (1) or Robin (2), dof is the degree
        of freedom we apply the boundary condition to (we are not obliged to specify
        a condition on every dof on the boundary if we don't wish to), and value
        is the value we set the boundary condition to take
        """
        normal_strain_target = 0.0
        tangent_strain_target = 0.2
        u_n = normal_strain_target*self.w
        u_t = tangent_strain_target*self.w
        # For the initial stage, we apply the normal displacement u_n to achieve the normal strain target
        if self.problem_step == 0:
            bcs = [
                [1, [0, [0, 0], 0.]],
                [1, [0, [0, 1], 0.]],
                [1, [1, [1], 0.]],
                [2, [0, [0, 0], u_n]],
                [2, [0, [0, 1], 0.]],
                [2, [1, [1], 0.]]
                ]
        # Then for the second stage, we apply the tangential displacement u_t to achieve the tangential strain target, while keeping the normal displacement fixed
        elif self.problem_step == 1:
            bcs = [
                [1, [0, [0, 0], 0.]],
                [1, [0, [0, 1], 0.]],
                [1, [1, [1], 0.]],
                [2, [0, [0, 0], u_n]],
                [2, [0, [0, 1], u_t]],
                [2, [1, [1], 0.]]
                ]
        return bcs
    
    def set_material_1_properties(self):
        """
        Sets material parameters. Because this is a Julia material model, this function has to be called *before* the set materials function because it needs to write the properties to a file that the Julia material model can read.
        """
        # Set the the grain size distribution parameters
        dmin = 0.001  # Minimum grain size
        α = 2.6  # Power law term (between 2 and 3) for the ultimate grain size distribution
        dmax = 0.105  # Maximum grain size

        # Set the quantities we require to calculate the minimum and maximum solid fractions
        α_upper = 0.4  # Leading term for the upper bound of the solid fraction
        α_lower = 0.6  # Leading term for the lower bound of the solid fraction
        u_index = 0.3  # Index for the upper bound of the solid fraction
        l_index = 0.3  # Index for the lower bound of the solid fraction

        # Set the material values
        α_upper = 0.4  # Leading term for the upper bound of the solid fraction
        α_lower = 0.6  # Leading term for the lower bound of the solid fraction
        u_index = 0.3  # Index for the upper bound of the solid fraction
        l_index = 0.3  # Index for the lower bound of the solid fraction

        # Set the material values
        K_bar = 13833.0  # Nonlinear bulk stiffness (MPa)
        G_bar = 7588.0  # Nonlinear shear stiffness (MPa)
        h1 = 6/5.  # First 3D Cosserat kinematic model parameter
        h2 = 3/10.  # Second 3D Cosserat kinematic model parameter
        h3 = 6/5.  # Third 3D Cosserat kinematic model parameter
        h4 = 3/10.  # Fourth 3D Cosserat kinematic model parameter
        n_ε = 0.0  # Index of nonlinearity in the volumetric elastic strains
        n_φ = 0.0  # Index of nonlinearity in the solid fraction
        L_bar = 0.00001  # Cosserat torsional stiffness (zero, but given a small value for numerical reasons)
        Gc_bar = G_bar/((h1 - h2))  # First Cosserat shear stiffness (MPa)
        H_bar = 3*G_bar/(2*(h3 + h4)) # Second Cosserat shear stiffness (MPa)
        Hc_bar = 3*G_bar/(2*(h3 - h4))  # Third Cosserat shear stiffness (MPa)
        θ_γ = 1 - ((3 - α)/(5 - α))*((1 - (dmin/dmax)**(5 - α))/(1 - (dmin/dmax)**(3 - α)))  # Grain size parameter for the strains
        θ_κ = 1 - ((3 - α)/(7 - α))*((1 - (dmin/dmax)**(7 - α))/(1 - (dmin/dmax)**(3 - α)))  # Grain size parameter for the curvatures
        Ec = 4.65  # Grain crushing strength (MPa)
        M = 1.7  # Critical state line slope in the p-q plane
        ζ = 0.5  # Dilaton parameter

        # Set the numerical tolerance of the Newton-Raphson method
        ABSTOL = 1.e-12  # Absolute tolerance
        RELTOL = 1.e-12  # Relative tolerance
        # Set the maximum number of iterations for the Newton-Raphson method
        MAXITERS = 100

        # Now, we write the material parameters that the integration model needs (which is not all of them) to a file that the Julia material model can read
        material_properties = """const dmax::Float64 = """ + str(dmax) + """\nconst α_upper::Float64 = """ + str(α_upper) + """\nconst α_lower::Float64 = """ + str(α_lower) + """\nconst u_index::Float64 = """ + str(u_index) + """\nconst l_index::Float64 = """ + str(l_index) + """\nconst K_bar::Float64 = """ + str(K_bar) + """\nconst G_bar::Float64 = """ + str(G_bar) + """\nconst Gc_bar::Float64 = """ + str(Gc_bar) + """\nconst L_bar::Float64 = """ + str(L_bar) + """\nconst H_bar::Float64 = """ + str(H_bar) + """\nconst Hc_bar::Float64 = """ + str(Hc_bar) + """\nconst θ_γ::Float64 = """ + str(θ_γ) + """\nconst θ_κ::Float64 = """ + str(θ_κ) + """\nconst h1::Float64 = """ + str(h1) + """\nconst h2::Float64 = """ + str(h2) + """\nconst h3::Float64 = """ + str(h3) + """\nconst h4::Float64 = """ + str(h4) + """\nconst n_ε::Float64 = """ + str(n_ε) + """\nconst n_φ::Float64 = """ + str(n_φ) + """\nconst Ec::Float64 = """ + str(Ec) + """\nconst M::Float64 = """ + str(M) + """\nconst ζ::Float64 = """ + str(ζ) + """\nconst ABSTOL = """ + str(ABSTOL) + """\nconst RELTOL = """ + str(RELTOL) + """\nconst MAXITERS = """ + str(MAXITERS)
        with open('libplast_Cosserat3D-nonlinear-Breakage_material-parameters.jl', 'w', encoding="utf-8") as f:
            f.write(material_properties)
        return

    def set_materials(self):
        """
        Create material objects and set material parameters
        """
        mats = []
        # load material #1
        env_lib = 'dummy_value'#ngeo_parameters.env_lib
        umat_lib_path = 'also_a_dummy_value'#ngeo_parameters.umat_lib_path
        umat_lib = "libplast_Cosserat3D-nonlinear-Breakage.jl"
        umat_id = 1
        # Set the material properties (unlike for the other materials, this has to be done before the set_materials function is called)
        self.set_material_1_properties()
        # Load the Julia material
        mat = UserJuliaMaterial(env_lib, umat_lib, umat_id)
        mats.append(mat)
        print("mats: ", mats)
        input()
        return mats
    
    def set_solver_params(self):
        self.slv.incmodulo = 1
        self.slv.dtmax = 0.1
        self.slv.tmax = 1.0
        ninc = int(self.slv.tmax/self.slv.dtmax)   
        self.slv.nincmax = ninc
        self.slv.convergence_tol = 10**-6
        self.slv.removezerolines = False


# Load the finite element formulation
my_FEformulation = Cosserat1DFEformulation()
my_FEproblem = CosseratBKG1DFEproblem(my_FEformulation)
# Set the solver parameters
my_FEproblem.set_solver_params()
# Set the filename to save to
saveto = "confining_loading.xdmf"
# Set the boundary conditions
my_FEproblem.bcs = my_FEproblem.set_bcs()
my_FEproblem.feobj.symbolic_bcs = sorted(my_FEproblem.bcs, key=itemgetter(1))
my_FEproblem.feobj.initBCs()
converged = my_FEproblem.solve(saveto)  # This saves the first confining loading part of the problem
# Now we change the boundary conditions
my_FEproblem.problem_step = 1
my_FEproblem.bcs = my_FEproblem.set_bcs()
my_FEproblem.feobj.symbolic_bcs = sorted(my_FEproblem.bcs, key=itemgetter(1))

#my_FEproblem.slv.tmax = 2.
#my_FEproblem.slv.dtmax = .5
#my_FEproblem.slv.nitermax = 500
#my_FEproblem.slv.nincmax = 1000000
#my_FEproblem.slv.convergence_tol = 1.*10**(-tolerance_level)  # has to be bigger than the materials

# Set the filename for the shearing part of the problem
saveto = "shearing_loading.xdmf"
converged = my_FEproblem.solve(saveto, summary=False)
