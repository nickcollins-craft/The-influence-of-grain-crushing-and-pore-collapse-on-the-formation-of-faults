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