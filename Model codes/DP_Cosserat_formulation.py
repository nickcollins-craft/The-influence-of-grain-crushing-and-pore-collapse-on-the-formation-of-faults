'''
Created on Nov 05, 2018

@author: Alexandros Stathas
'''
from dolfin import *
import numpy as np
from _operator import itemgetter
import warnings
from ffc.quadrature.deprecation import QuadratureRepresentationDeprecationWarning
from dolfin.cpp.io import HDF5File
from ngeoFE.feproblem import UserFEproblem, General_FEproblem_properties
from ngeoFE.fedefinitions import FEformulation
from ngeoFE.materials2 import UserJuliaMaterial
from ngeoFE_unittests import ngeo_parameters


warnings.simplefilter("once", QuadratureRepresentationDeprecationWarning)


class Cosserat1DFEformulation(FEformulation):
    '''
    Defines a user FE formulation
    '''
    def __init__(self):
        # Number of stress/deformation components
        self.p_nstr = 4
        # Number of Gauss points
        self.ns = 1
    
    def generalized_epsilon(self, v):
        """
        Set user's generalized deformation vector
        """
        scale_u = 1.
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
        self.degree = 1
        element1 = VectorElement("Lagrange", cell, degree=self.degree, dim=2)
        element2 = FiniteElement("Lagrange", cell, degree=self.degree)
        element = MixedElement([element1, element2])
        return element

           
class Cosserat1DFEproblem(UserFEproblem):
    """
    Defines a user FE problem for given FE formulation
    """
    def __init__(self, FEformulation):
        self.description = "Example of 1D problem, Cosserat continuum with Drucker Prager material"
        scale = 1.
        self.problem_step = 0
        super().__init__(FEformulation)
    
    def set_general_properties(self):
        """
        Set here all the parameters of the problem, except material properties
        """
        self.genprops = General_FEproblem_properties()
        # Number of state variables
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
        subdomains.set_all(0)  # Assigns material/props number 0 everywhere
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
        tmp[23 - 1] = 0.5
        tmp[24 - 1] = 0.005
        tmp[28 - 1] = 0.005
        tmp[32 - 1] = 0.005

        self.feobj.svars2.interpolate(Constant(tmp))
        
        # Modify the stresses (for Paraview plotting purposes), noting that tension is positive
        tmp = np.zeros(4)
        tmp[1 - 1] = -13833.0*3*0.005
        self.feobj.sigma2.interpolate(Constant(tmp))
        # Modify the generalised displacements (for Paraview)
        tmp = np.zeros(3)
        self.feobj.usol.interpolate(Constant(tmp))
        pass
        
    def set_bcs(self):
        """
        Set boundary conditions for the user problem / could be replaced by external mesher, e.g. Abaqus, Gmsh...
        """
        u_n = 0.005
        u_t = 0.005
        bcs = []
        if self.problem_step == 0:
            bcs = [
                [1, [0, [0, 0], 0.]],
                [1, [0, [0, 1], 0.]],
                [1, [1, [1], 0.]],
                [2, [0, [0, 0], 0.]],
                [2, [0, [0, 1], 0]],
                [2, [1, [1], 0.]],
                ]
        elif self.problem_step >= 1:
            bcs = [
                [1, [0, [0, 0], 0.]],
                [1, [0, [0, 1], 0.]],
                [1, [1, [1], 0.]],
                [2, [2, [0, 0], 0.]],
                [2, [0, [0, 1], u_t]],
                [2, [1, [1], 0.]], 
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
        umat_lib = "libplast_Cosserat3D-nonlinear-Breakage.jl"
        umat_id = 1
        mat = UserJuliaMaterial(env_lib, umat_lib, umat_id)
        mat.props = self.set_material_1_properties()
        mats.append(mat)
        return mats
    
    def set_material_1_properties(self):
        """
        Sets material parameters
        """
        g1 = 8./5.; g2 = 2./5.; g3 = 0; g4 = 0.
        h1 = 2./3.; h2 =-1./6.; h3 = 2./3.; h4 = -1./6.;
        K = 666.66; G = 1.*10.**3.; Gc = 0.5*10.**3.; L = 1*10**(2.); R = 10.*10.**(-3.);
        MG = G*(R**2.)/h3 ; MGc = MG;  
        tanfi = 0.5; cc = 0.;
        tanpsi = 0.; Hsfi = 0.; Hscc = -0.;
        eta1 = 0.0
        prop_num = 29
        props = np.zeros(prop_num)
        props[0] = K
        props[1] = G
        props[2] = Gc
        props[3] = L
        props[4] = MG
        props[5] = MGc
        props[9] = R
        props[10] = tanfi
        props[11] = cc
        props[12] = tanpsi
        props[13] = Hsfi
        props[14] = Hscc
        props[15] = h1
        props[16] = h2
        props[17] = h3
        props[18] = h4
        props[19] = g1
        props[20] = g2
        props[21] = g3
        props[22] = g4
        props[23] = eta1
        return props

    def give_me_solver_params(self, scale_t=1.):
        self.scale_t = scale_t
        self.slv.incmodulo = 1
        self.slv.dtmax = 1.0*self.scale_t
        self.slv.tmax = 1.*scale_t
        ninc = int(self.slv.tmax/self.slv.dtmax)
        self.slv.nincmax = 50
        self.slv.convergence_tol = 10**-6
        self.slv.removezerolines = False
            
    def run_analysis_procedure(self, reference_data_path):
        saveto = reference_data_path + "Cosserat_1D_Drucker-Prager_test_step_0" + "_App_1" + ".xdmf"
        self.problem_step = 0
        self.bcs = self.set_bcs()
        self.feobj.symbolic_bcs = sorted(self.bcs, key=itemgetter(1))
        print("initial")
        converged = self.solve(saveto, summary=True)
        scale_t_program = [self.scale_t, self.scale_t, self.scale_t, self.scale_t, self.scale_t, self.scale_t]
        ninc = [100, 100, 100, 100, 100, 100]

        print("shearing1")
        nsteps = 6
        self.problem_step = 1
        #for i in range(nsteps):
        scale_t = self.scale_t#scale_t_program[i]
        self.slv.nincmax = 100#ninc[i] 
        self.slv.dtmax = 0.1*scale_t
        self.slv.dt = self.slv.dtmax
        self.slv.tmax = self.slv.tmax + 6*self.scale_t#1.*scale_t
        self.feobj.symbolic_bcs = sorted(self.set_bcs(), key = itemgetter(1))
        self.feobj.initBCs()
        saveto = reference_data_path + "Cosserat_1D_Drucker-Prager_test_step_1_App_1.xmf"#" + str(i + 1) + "_App_1" + ".xdmf"
        converged = self.solve(saveto, summary=True)
        return converged
