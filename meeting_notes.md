# Meeting notes I don't remember when with Ioannis and Jean
 - Recalibration of old model, simulations correspondingly
 - Simulation (FEM with old model)
 - Plots with cross-section at key times

# Meeting notes 2025.07.01 Unscheduled moderate length meeting with Jean
  - Better to verify just that fitting on B and on gamma_p_21 give essentially the same result
  - Truncate LSA plots at about 0.05, really getting far away from being valid after that
  - Better to show initial predictions of shear band thickness from LSA and by FEM on a scatter plot (can probably also move these to discussion)
  - Good to discuss how the model is more physical than the last one and we have a more physical critical state that we sort of converge to regardless (even as it varies with B and phi)
  - However, should verify the values of F over the simulation to make sure that is indeed the case
  - Can also show an image in the discussion of "here's a typical simulation, here's what the B distribution looks like, here's gamma_t (or p) and here gamma_t_dot (or p_dot)" rather than trying to fit on gamma_t_dot
  - Jean broadly doesn't expect the solid fraction to play much role in the initial localisation thickness, but has suggested I have a look in the experimental literature to see if there's any evidence. Look at Alexandre's paper, plus I have found two by Wang & Lade, one by Cino, one by Ronnie Borja, one by Alshibli & Sture that I can look into and see if there's any discussion of the issue
  - Also interesting to note that even if the microstructure within the bands is different, we have very similar band widths generally

# Very short conversation with Jean
 - Good to plot the quantities' evolutions at the centre of the shear band
 - In the introduction, need to structure it to make clear what we bring with the new model

# Meeting notes 2025.06.03 Short discussion with Ioannis
 - Shear for (much) longer
 - Do the original model simulations
 - Cosine fitting
 - There may be a memory leak that is causing the problem with the cluster

# Meeting notes 2025.05.27 Short discussion with Ioannis and Jean

 - Introduce the perturbation to the centre and see what it gives
 - Do FEM simulations with the old model (but calibrated appropriately for Bentheim)
 - Can LSA to understand the variation with dmax when comparing with FEMs that vary it
 - Prioritise these ahead of 2D system
 - 2D they agree that having some more elements between the boundaries is probably the way to go
 
# Meeting notes 2025.05.22 Short discussion with Jean
 - Also had a meeting on the 21st to discuss LSA results
 - Constant volume FEM simulation completed, two shear bands
 - Partial results for constant confining stress, three shear bands
 - Jean would like me to try doing sensitivity analysis on the mesh (i.e. make sure we have enough elements)
 - Also should try varying dmax to see if that changes the shear band pattern
 - Should try the constant confining stress in two dimensions to see what happens

# Meeting notes 2025.05.06 (Ioannis throughout, then Itai drop out 90% of the way through, Jean drop out 95% through)
 - Comparison with experiments can be good
 - Nonlinear in volumetric strain elasticity
 - I get the feeling Itai isn't quite satisfied with the energy expression that doesn't depend on rho_s
 - He has also suggested in this case having unchanging rho_s (rather than following Ebrahim)
 - Has mentioned he is working on something with Yanni (or has already done??) that includes energy dependence on rho_s
 - Otherwise, full steam ahead, they are generally happy with calibration (can maybe use more points however) and the details of the model

# Meeting notes 2025.03.31 (Jean throughout, Itai at start then Ioannis joined after Itai left)
 - Make the paper more focused on deformation band rather than fault
 - Less self-citation, go to the original sources for claims
 - Show schematics of fault in Figure 1 (can possibly group Breakage together, have a big conceptual figure)
 - Show fewer things on plots, e.g. just have constitutive behaviour, then go to the localisation on a separate plot
 - Show kinematics in volumetric strain, and possibly also shear strain ratio (so like an evolving beta parameter in Drucker--Prager)
 - Appendicise the matching simulations
 - Show FEM figures with current models (for Ioannis and Jean)
 - Try replacing Heavide with absolute value or sinus function
 - Meeting 10:10 a.m. Thursday 10th

# Meeting notes 2025.03.04 (with Jean)
 - Try running code with parameters that should replicate the original system (so same material parameters, and set the values so we get the omega=0 system)
 - Good to see the effect of changing elasticity on localisation
 - Can try normalising the system as well
 - It could be interesting to compare our yield surface with that obtained in the more classical model used by geologists (see Baud et al 2006 paper)
 - Ask Jérémy about access to the cluster

# Meeting notes 2025.02.04 (with Ioannis)

 - Emphasis in paper on breakage, and solid fraction allows us to model the dilative force (even if for deep rocks we are at essentially constant volume)
 - In the (near) future, we could also try modelling Riedel bands, and/or trying to upscale the system so it looks like an interface model. He thinks that any work with chemistry is likely to be difficult and time-consuming, because it adds new time and length scales into the system
 - We can use juliacall to move the Julia material model into Python so I won't need to export a .so file (or similar)
 - Okay the play: Need to add a new class to materials.py that is called UserJuliaMaterial or similar, it will contain the init method which loads the library (which is all in one file), and the userJuliamatGP method (or similar) which must have exactly the same input and output as the current function, but inside it can look different because we don't need to do the various conversions. We have our Julia material library, all in one file, and we call the UserJuliaMaterial class in the same way that we would call any other class. So the interfaces with the rest of Numerical Geolab should look the same, but what happens in the library that is called is up to me. It is also better that the material parameters are passed as an argument when initialising the function.
 - I need to test the userjuliamat against the integrations that I have done with my current code (so I have reference values), and I need to be careful to check that the variables are updated in the correct way (because other material models have been built in Fortran, where the storage order is different)

# Meeting notes 2024.08.14

 - Title could be something like volumetric response of cataclastic faults due to pore collapse, dilation, grain crushing, competition between these things, maybe don't mention permeability reduction because there are other ways of knowing about that. Basically a little bit more technical to convey what the results actually are in the paper
 - In affiliations, remove ParisTech, check Institute
 - No need to go too into details for energetic conjugate of $\phi$, can sort of just mention in passing
 - Take $\varepsilon_{v}^{e}$ out of C and D expressions and just multiply through for the energy, because it's a common factor. Also D definition missing an $^{e}$
 - Give more details on what $n_{\phi}$ and $n_{\varepsilon}$ actually are, their function (i.e. can better replicate the density and pressure dependence observed in wave speeds)
 - For each type of test, look at the conjugate behaviour i.e. $p$ for the constant volume test and $\varepsilon_{v}$ for the constant pressure
 - Try have some preliminary results for the next meeting i.e. make sure we recover the old model in the limiting case, see if there are any experimental results on grain crushing along a convenient (e.g. pure volumetric compaction) load path to see how the model does
 - Tentatively have the paper done by the end of the year
 

# Meeting notes 2024.07.10

 - Think of titles that are better for geophysics, can think faults, shear bands etc. Maybe think of several and send to supervisors
 - Write abstract without results to help clarify thinking
 - Start introduction with what problem is being solved. What is currently there can go later. Start with problems, then go to tools. What, why, how. Can have a Fig 1 that is a cartoon of system, one dilating and one crushing.
 - Be more positive about our previous work, say "we go farther", rather than "we didn't"
 - Typo in $\dot{a}_{i}=\frac{\partial\dot{a}_{i}}{\partial t}$, should be $\dot{a}_{i}=\frac{\partial a_{i}}{\partial t}$. Also reduce the mathsiness of this bit (all the "belongs to R^3" etc)
 - Make it a story, address in geophysics context, can add experiemental data if it helps the narrative
 - F(x) should be F(x,B), also in the figure legend, can write in caption $F(x,B)=(1-B)F_{0}(x)+BF_{u}(x)$ (or w, or whatever symbol)
 - Need to mention what p_hat is in this context (probability density)
 - Get rid of second member in 4, 5, 6, explain the meaning of the grading constants
 - Small strain is a first approximation, look in Alexandros' paper to see whether finite stuff is worth mentioning
 - "Old model" -> emphasise physics. Better structure is to present the new model, and show how it reduces to the previous model in certain cases.
 - Can get rid of eq 20-24 (C_ijkl etc)
 - Move porosity back up to state variable section, sell the section like "how to describe the state of a fault"
 - Prove that Itai mode is equivalent to Coussy mode (so write this in the same notation)
 - Use solid fraction rather than porosity
 - Use c from Ebrahim rather than Alessandro, if still relevant use "grains themselves" or similar, rather than "granular skeleton"
 - Calibration -> parametric study (i.e. the range of values that we will explore, need to pull from the literature I guess, because experimental calibration not so possible when thinking about 10km depth)
 - Polish paper structure, contstant volume -> pressure changes and permeability changes (a priori no porosity changes associated with it), constant confining stress show contribution of porosity and breakage to permeability changes


# Meeting notes 2024.06.11

 - Just have one model as a continuous change between the two (so special cases)
 - Applications to soil, fault gouge, needs to be less stiff
 - Try and non-dimensionalise the system
 - Use David's work, for equations 3+4 look in the paper of Loret. Can use this as a general model
 - Look more at volumetric aspects of fault, we are in the early stage of shearing
 - Alessandro model derived from mass conservaion (or look through Ebrahim work)
 - Need to explain link between our energy E_phi and the classic expression in Coussy, where porosity is conjugate to the pore pressure.
 - Try and think what would happen if we add fluids
 - Message "volumetric response of faults in light of breakage and porosity"
 - Can almost just put energy, say just follow procedure of Collins-Crafet et al. (2020) to look at the permeability changes, plot across the fault
 - See if anyone has covered the aspect of grain crushing in faults
 - Need to really fundamentally rewrite the paper
 - So write a scaffold that shows the intended structure:
   - Intro and problem statement
   - Describe old model
   - New model
   - Take it to faults (can do constant volume and constant pressure)
   - Can indicate what figures I might want

