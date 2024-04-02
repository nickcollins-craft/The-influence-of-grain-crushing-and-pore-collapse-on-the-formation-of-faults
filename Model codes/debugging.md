# The problem: s_bar is increasing monotonically with Λ in my horizontal band bifurcation code.
## Possible sources of error:
### The material model
- The material model could be wrong i.e. it is not following the path it should. However, "by eye" it looks very similar to what is in the paper, so this is currently allocated a low probability.
    - I could test this by following a loading path with a known solution (pure volumetric with omega set to 0 or 90 degrees, not sure about any others)
- The values of the incremental stiffness matrix could be incorrect. As this is complex and I don't have ready availability of a "true" source, this is allocated a medium probability.
    - The matrices being written as matrices (rather than tensors) and then being reshaped may lead to things not being where I expect them to be. I could try writing comparison function that are directly tensors to see if I get the same result
### The bifurcation matrix
 - There may be some error in the bifurcation matrix introduced when I restructured and changed engines. This is allocated a medium probability, because I do a lot more manually what was previously automatic.
    - I can open two Julias, download the old file from the repository, and compare the output one by one of the two bifurcation matrices. This is easiest, so it is where I will start.
### The horizontal band code
 - There may be some error introduced during restructuring. There are many packages and moving parts involved, so this is allocated a medium probability.
    - See if I can compare random values of the numericised bifurcation matrix and determinant, using two copies of Julia.
    - I can also try and eliminate any extraneous packages, maybe there is a conflict causing odd behaviour.
    - Also worth checking the order of the polynomial function parameters again.

## Debugging notes:
### Bifurcation matrix
 - Old code forgot Fep in the linear momentum balance, so that needs to be added
 - @tensor macro no longer works in the way it was originally written, and using the @tensor begin ... end, the system struggles because it doesn't have promotion rules for the symbolic variables. So, re-written using loops. I have tried to be less "clever" with the loops and basically just written them as they appear.
 - There is a noticeable difference in the _order_ of the indices as they appear in the bifurcation matrix, which seems like a big clue. However, _a priori_ there is no way of knowing which is right without doing the hand calculations, which seems very very heavy.
 - My thought is to use Mathematica to check, and Inria seemingly has a licence I can use, so I will do that.
 #### 2024.02.14 Debugging bifurcation matrix
 - Manually check between Mathematica symbolic bifurcation matrix entries and old_bifurcation_matrix.jl (so one from public repo, rewritten to get rid of tensor operations stuff)
 - Perfect match for first 3 rows, differs from Row 4, column 1. In Julia, see lots of Eepsym that are not in Mathematica (as far as I can tell, but re-check), but Mathematica also shows lots of Keps that are not in Julia.
 - Mathematica also didn't show any Feps in columns 4-6, so I probably forgot them there (or realistically set them to zero, because they identically were), so should also go back and check that carefully.
 #### 2024.03.31 Further bifurcation matrix debugging
 - Using Einsum.jl, I have a reasonably elegant and compact way of doing the momentum balances, and it seems to match what is in the Mathematica code, absent some Fepsym terms that I do appear to have forgotten in the Mathematica code (or implicitly set to zero)
 - I will now try integrating it into the old horizontal time bifurcation (creating a new code to do that, and removing the call to TensorOperations that would otherwise have been used for this)
 - I have created the einsum_horizontal_band_bifurcation.jl code that calls the einsum-constructed matrix, and also calls einsum within polyΛβ_bar to replace something that was previously annoying with TensorOperations
 - It seems to localise, but not sure if it does it too soon, whether the predicted wavelengths etc are any good, so need to compare with the Mathematica code further
 #### 2024.04.01 More comparison of Mathematica and Julia
 - Trying the bifurcation matrix at initial time, it seems to match basically perfectly between Mathematica and Julia, minus some decimal precision and one term where I'm not sure about the sign (this may just be because of the way Julia prints it)
 - However, when I push the h^2 integration further (say to 5 seconds out of the 80 total), there are substantial differences between some terms (occasionally, orders of magnitude). This is not so much the case for the terms on the main diagonal, although there is some difference, but the off-diagonal terms are markedly smaller in Julia
 - Checking the value of the state variables, they are close to basically numerical accuracy indentical between the Mathematica results and the Julia integration code, so I don't think that is the source of the problem
 - Julia values of Eep_res are tiny compared to those in Mathematica (orders of magnitude smaller, about 3.5 vers 19500). Hm!
 - Rewriting using the A_ij, B_ij helper functions as in the Mathematica code gets it to match, seemingly perfectly (I haven't checked every entry in the array, but at the end of the simulation choosing selected ones they are the same).
 - Now, pushing the bifurcation array to the same point (5 seconds in out of 80), there is almost perfect match, less terms of order numerical precision. To note that I had to put the lambda term at the end of the outer product that I use to calculate Eep etc in order to get the terms in the bifurcation matrix to match (otherwise they are in the swapped off-diagonal position i.e. entry 1,2 is in the 2,1 slot and vice versa). I don't think this matters, seeing as we get the determinant ultimately, but I still prefer to match as closely as possible. I have made the equivalent change to the non-h^2 ones, but have not yet tested it.
 - Doing a preliminary test of the classical integrator against Mathematica, there are several terms which have quite good match, different in the third or fourth digit, there are other terms which are same order but off by a reasonable factor (say x3), and there are some terms (say the 2,1 entry) which appear in Mathematica but not Julia. So, maybe a bit more investigation required on this. I have also tried to set the xi parameter in Mathematica to 500 to get as close as possible to the sharp model (xi at 1000+ died, NDSolve couldn't handle it).
 #### 2024.04.02 Bifurcation matrix now matches, continuing debugging sequence
 - After instead deciding to call lambda_gamma and lambda_kappa via functions in Eep etc, the terms in the bifurcation matrix from Mathematica and the classical integrator now match to about the level I would expect i.e. at 5s out of 80s, difference is in about the 4th number of a term. To me this seems perfect, so I will surpress all the numerical attempts at calculating lambda_gamma etc.
 - Assessing the value of the polynomial given arbitrary s and Lambda at t=0.5, h^2 integrator matches perfectly with Mathematica, so continue on the checklist.
 - The roots produced for h^2 integrator and Mathematica are at perfect match at t=0.5, Lambda = 10, so continue down the checklist.
 - Largest root is also a perfect match (other than a sign flip for optimisation reasons), so continue on the checklist.
 - Structure of the Mathematica code means that it returns zero when no localisation, but my Julia code finds Lambda_max near 200 at this early stage, so seems like it's probably correct.