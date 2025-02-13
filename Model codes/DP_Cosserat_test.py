'''
Created on Nov 5, 2018

@author: Alexandros Stathas

Contains unit tests of ngeoFE applied to the Cosserat continuum in 1D with the Drucker-Prager model

'''
from dolfin import *
from DP_Cosserat_formulation import Cosserat1DFEformulation, Cosserat1DFEproblem
from ngeoFE_unittests import ngeo_parameters

reference_data_path = ngeo_parameters.reference_data_path    

notfirsttime = True
my_FEformulation = Cosserat1DFEformulation()
my_FEproblem = Cosserat1DFEproblem(my_FEformulation)
my_FEproblem.give_me_solver_params(scale_t=1.)
converged = my_FEproblem.run_analysis_procedure(reference_data_path)
print("converged = ", converged)