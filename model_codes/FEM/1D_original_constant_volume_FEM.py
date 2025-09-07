'''
Created on Feb 13, 2025

@author: Nicholas Collins-Craft
'''
from dolfin import *
import numpy as np
from _operator import itemgetter
import warnings
import time
import os
from mpi4py import MPI
from ffc.quadrature.deprecation import QuadratureRepresentationDeprecationWarning
from dolfin.cpp.io import HDF5File
from ngeoFE.feproblem import UserFEproblem, General_FEproblem_properties
from ngeoFE.fedefinitions import FEformulation
from ngeoFE.materials import UserJuliaMaterial
from ngeoFE import ngeo_parameters

start_time = time.time()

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
        self.description = "Example of 1D problem, Cosserat continuum with original Cosserat Breakage Mechanics material"
        self.problem_step = 0
        self.imp = imp  # Imperfection size in mm
        super().__init__(FEformulation)
    
    def set_general_properties(self):
        """
        Set here all the parameters of the problem, except material properties
        """
        self.genprops = General_FEproblem_properties()
        # Number of state variables
        self.genprops.p_nsvars = 177
    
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
        p_nought = 200.0
        γ_11_0 = (1/3)*p_nought/8.5E3
        # Modify the state variables (that correspond to the initial conditions)
        tmp = np.zeros(self.genprops.p_nsvars)
        tmp[62 - 1] = γ_11_0
        tmp[66 - 1] = γ_11_0
        tmp[70 - 1] = γ_11_0
        # We can also write in the total strains, which are just the initial elastic strains
        tmp[(82 - 1):(99 - 1)] = tmp[(62 - 1):(79 - 1)]
        # The volumetric strains of the elastic and total parts are also the same
        tmp[118 - 1] = tmp[62 - 1] + tmp[66 - 1] + tmp[70 - 1]
        tmp[138 - 1] = tmp[118 - 1]

        self.feobj.svars2.interpolate(Constant(tmp))
        
        # Modify the stresses (for Paraview plotting purposes), noting that tension is positive
        tmp = np.zeros(4)
        tmp[1 - 1] = -200.0
        self.feobj.sigma2.interpolate(Constant(tmp))
        # Modify the generalised displacements (for Paraview)
        tmp = np.zeros(3)
        self.feobj.usol.interpolate(Constant(tmp))
        pass
        
    def set_bcs(self):
        """
        Set boundary conditions for the user problem / could be replaced by external mesher, e.g. Abaqus, Gmsh...
        """
        u_n = 0.0
        u_t = 10.0#1*0.20*2*self.w*Cosserat1DFEformulation().scale
        bcs = [
            [1, [0, [0, 0], 0.]],
            [1, [0, [0, 1], 0.]],
            [1, [0, [1], 0.]],
            [2, [2, [0, 0], u_n]],
            [2, [0, [0, 1], u_t]],
            [2, [0, [1], 0.]],
            ]
        return bcs

    def set_materials(self):
        """
        Create material objects and set material parameters
        """
        mats = []
        # load material #1
        env_lib = ngeo_parameters.env_lib
        umat_lib_path = ngeo_parameters.umat_lib_path
        # First the normal material
        umat_lib = "libplast_Cosserat3D-original-Breakage"
        umat_parameters = "libplast_Cosserat3D-original-Breakage_material-parameters"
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

        # Set the coupling angle, which we are free to vary
        ω = 0.0  # Coupling angle (in radians)

        # Set the the grain size distribution parameters
        dmin = 0.001  # Minimum grain size
        α = 2.6  # Power law term (between 2 and 3) for the ultimate grain size distribution
        dmax = 0.5  # Maximum grain size

        # Set the mechanical material values
        K = 8.5E3  # Bulk stiffness (MPa)
        G = 6.9E3  # Shear stiffness (MPa)
        g1 = 8/9.  # First 3D Cosserat kinematic model parameter
        g2 = -2/9.  # Second 3D Cosserat kinematic model parameter
        g3 = 8/9.  # Third 3D Cosserat kinematic model parameter
        g4 = -2/9.  # Fourth 3D Cosserat kinematic model parameter
        h1 = 6/5.  # First 3D Cosserat kinematic model parameter
        h2 = 3/10.  # Second 3D Cosserat kinematic model parameter
        h3 = 6/5.  # Third 3D Cosserat kinematic model parameter
        h4 = 3/10.  # Fourth 3D Cosserat kinematic model parameter
        Ec = 7.33  # Grain crushing strength (MPa)
        M = 2.04  # Slope of the critical state line in the p-q space

        # Set the numerical tolerance of the Newton-Raphson method
        ABSTOL = 1.e-8  # Absolute tolerance
        RELTOL = 1.e-8  # Relative tolerance
        # Set the maximum number of iterations for the Newton-Raphson method
        MAXITERS = 100

        # Choose whether we add elasticity to the consistent tangent operator, and how much if so
        elasticity = "false"  # This is a string, so it can be "true" or "false"
        elasticity_factor = 0.0

        # Get the parameters that are calculated from the gsd parameters
        θ_γ = 1 - ((3 - α)/(5 - α))*((1 - (dmin/dmax)**(5 - α))/(1 - (dmin/dmax)**(3 - α)))  # Grain size parameter for the strains
        θ_κ = 1 - ((3 - α)/(7 - α))*((1 - (dmin/dmax)**(7 - α))/(1 - (dmin/dmax)**(3 - α)))  # Grain size parameter for the curvatures

        # Get the mechanical parameters that are calculated from K and G
        L = 0.000001  # Cosserat torsional stiffness (zero, but given a small value for numerical reasons)
        Gc = 3*G/(2*(h1 - h2))  # First Cosserat shear stiffness (MPa)
        H = 3*G/(2*(h3 + h4))  # Second Cosserat shear stiffness (MPa)
        Hc = 3*G/(2*(h3 - h4))  # Third Cosserat shear stiffness (MPa)


        # Now, we write the material parameters that the integration model needs (which is not all of them) to a file that the Julia material model can read
        material_properties = """const dmax::Float64 = """ + str(dmax) + """\nconst K::Float64 = """ + str(K) + """\nconst G::Float64 = """ + str(G) + """\nconst Gc::Float64 = """ + str(Gc) + """\nconst L::Float64 = """ + str(L) + """\nconst H::Float64 = """ + str(H) + """\nconst Hc::Float64 = """ + str(Hc) + """\nconst θ_γ::Float64 = """ + str(θ_γ) + """\nconst θ_κ::Float64 = """ + str(θ_κ) + """\nconst g1::Float64 = """ + str(g1) + """\nconst g2::Float64 = """ + str(g2) + """\nconst g3::Float64 = """ + str(g3) + """\nconst g4::Float64 = """ + str(g4) + """\nconst h1::Float64 = """ + str(h1) + """\nconst h2::Float64 = """ + str(h2) + """\nconst h3::Float64 = """ + str(h3) + """\nconst h4::Float64 = """ + str(h4) + """\nconst Ec::Float64 = """ + str(Ec) + """\nconst M::Float64 = """ + str(M) + """\nconst ω::Float64 = """ + str(ω) + """\nconst ABSTOL = """ + str(ABSTOL) + """\nconst RELTOL = """ + str(RELTOL) + """\nconst MAXITERS = """ + str(MAXITERS) + """\nconst elasticity::Bool = """ + elasticity + """\nconst elasticity_factor::Float64 = """ + str(elasticity_factor)
        with open('libplast_Cosserat3D-original-Breakage_material-parameters_1.jl', 'w', encoding="utf-8") as f:
            f.write(material_properties)
        return
    
    def set_material_2_properties(self):
        """
        Sets material parameters for the imperfection. Because this is a Julia material model, this function has to be called *before* the set materials function because it needs to write the properties to a file that the Julia material model can read.
        """
        
        # Set the coupling angle, which we are free to vary
        ω = 0.0  # Coupling angle (in radians)

        # Set the the grain size distribution parameters
        dmin = 0.001  # Minimum grain size
        α = 2.6  # Power law term (between 2 and 3) for the ultimate grain size distribution
        dmax = 0.5  # Maximum grain size

        # Set the mechanical material values
        K = 8.5E3  # Bulk stiffness (MPa)
        G = 6.9E3  # Shear stiffness (MPa)
        g1 = 8/9.  # First 3D Cosserat kinematic model parameter
        g2 = -2/9.  # Second 3D Cosserat kinematic model parameter
        g3 = 8/9.  # Third 3D Cosserat kinematic model parameter
        g4 = -2/9.  # Fourth 3D Cosserat kinematic model parameter
        h1 = 6/5.  # First 3D Cosserat kinematic model parameter
        h2 = 3/10.  # Second 3D Cosserat kinematic model parameter
        h3 = 6/5.  # Third 3D Cosserat kinematic model parameter
        h4 = 3/10.  # Fourth 3D Cosserat kinematic model parameter
        Ec = 7.33*0.95  # Grain crushing strength (MPa), with a 5% reduction to simulate the imperfection
        M = 2.04  # Slope of the critical state line in the p-q space

        # Set the numerical tolerance of the Newton-Raphson method
        ABSTOL = 1.e-8  # Absolute tolerance
        RELTOL = 1.e-8  # Relative tolerance
        # Set the maximum number of iterations for the Newton-Raphson method
        MAXITERS = 100

        # Choose whether we add elasticity to the consistent tangent operator, and how much if so
        elasticity = "false"  # This is a string, so it can be "true" or "false"
        elasticity_factor = 0.0

        # Get the parameters that are calculated from the gsd parameters
        θ_γ = 1 - ((3 - α)/(5 - α))*((1 - (dmin/dmax)**(5 - α))/(1 - (dmin/dmax)**(3 - α)))  # Grain size parameter for the strains
        θ_κ = 1 - ((3 - α)/(7 - α))*((1 - (dmin/dmax)**(7 - α))/(1 - (dmin/dmax)**(3 - α)))  # Grain size parameter for the curvatures

        # Get the mechanical parameters that are calculated from K and G
        L = 0.000001  # Cosserat torsional stiffness (zero, but given a small value for numerical reasons)
        Gc = 3*G/(2*(h1 - h2))  # First Cosserat shear stiffness (MPa)
        H = 3*G/(2*(h3 + h4))  # Second Cosserat shear stiffness (MPa)
        Hc = 3*G/(2*(h3 - h4))  # Third Cosserat shear stiffness (MPa)


        # Now, we write the material parameters that the integration model needs (which is not all of them) to a file that the Julia material model can read
        material_properties = """const dmax::Float64 = """ + str(dmax) + """\nconst K::Float64 = """ + str(K) + """\nconst G::Float64 = """ + str(G) + """\nconst Gc::Float64 = """ + str(Gc) + """\nconst L::Float64 = """ + str(L) + """\nconst H::Float64 = """ + str(H) + """\nconst Hc::Float64 = """ + str(Hc) + """\nconst θ_γ::Float64 = """ + str(θ_γ) + """\nconst θ_κ::Float64 = """ + str(θ_κ) + """\nconst g1::Float64 = """ + str(g1) + """\nconst g2::Float64 = """ + str(g2) + """\nconst g3::Float64 = """ + str(g3) + """\nconst g4::Float64 = """ + str(g4) + """\nconst h1::Float64 = """ + str(h1) + """\nconst h2::Float64 = """ + str(h2) + """\nconst h3::Float64 = """ + str(h3) + """\nconst h4::Float64 = """ + str(h4) + """\nconst Ec::Float64 = """ + str(Ec) + """\nconst M::Float64 = """ + str(M) + """\nconst ω::Float64 = """ + str(ω) + """\nconst ABSTOL = """ + str(ABSTOL) + """\nconst RELTOL = """ + str(RELTOL) + """\nconst MAXITERS = """ + str(MAXITERS) + """\nconst elasticity::Bool = """ + elasticity + """\nconst elasticity_factor::Float64 = """ + str(elasticity_factor)
        with open('libplast_Cosserat3D-original-Breakage_material-parameters_2.jl', 'w', encoding="utf-8") as f:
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
        saveto = save_data_path + "constant_volume_omega_0_p_200.xdmf"
        self.problem_step = 0
        self.bcs = self.set_bcs()
        scale_t = self.scale_t
        self.slv.dtmax = 0.05*scale_t
        self.slv.dt = self.slv.dtmax
        self.slv.tmax = 1
        self.feobj.symbolic_bcs = sorted(self.set_bcs(), key=itemgetter(1))
        self.feobj.initBCs()
        converged = self.solve(saveto, summary=True)
        return converged


save_data_path = "./reference_data/original_"#"/scratch/ncc/data/CBM/FEM/constant_confining_stress/constant_volume_calibrated_200_elements_1m/"#"/scratch/ncc/data/CBM/FEM/constant_volume/calibrated_200_elements_with_imperfection/"#
#notfirsttime = True
my_FEformulation = Cosserat1DFEformulation()
imperfection_size = 1  # Imperfection size in mm
my_FEproblem = Cosserat1DFEproblem(my_FEformulation, imperfection_size)
my_FEproblem.give_me_solver_params(scale_t=1.)
converged = my_FEproblem.run_analysis_procedure(save_data_path)
print("converged = ", converged)

# Clean up the files
comm = MPI.COMM_WORLD
rank = comm.Get_rank()
if rank == 0:
    if os.path.exists('libplast_Cosserat3D-original-Breakage_1.jl'):
        os.remove('libplast_Cosserat3D-original-Breakage_1.jl')
    if os.path.exists('libplast_Cosserat3D-original-Breakage_2.jl'):
        os.remove('libplast_Cosserat3D-original-Breakage_2.jl')
    if os.path.exists('libplast_Cosserat3D-original-Breakage_material-parameters_1.jl'):
        os.remove('libplast_Cosserat3D-original-Breakage_material-parameters_1.jl')
    if os.path.exists('libplast_Cosserat3D-original-Breakage_material-parameters_2.jl'):
        os.remove('libplast_Cosserat3D-original-Breakage_material-parameters_2.jl')

comm.Barrier()  # Ensure all processes have finished before exiting
end_time = time.time()
print("Elapsed time: ", end_time - start_time, " seconds")