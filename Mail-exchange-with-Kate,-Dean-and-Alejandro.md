Just collecting some mails from Kate, Dean and Alejandro:

```
Dear Kate,

we are having some discussions within a subset of the ETMC about the
work required to move QUDA to a point at which the library would be able
to handle the performance-critical parts of an nf=2+1+1 twisted clover HMC.

As far as I can tell, the first major modifications (beyond the
substantial task of getting the non-degenerate twisted clover operator
and the corresponding inverse clover field up and running, as required
for an even-odd-preconditioned action) would be in computeCloverForce
and its siblings.

If I understand correctly, multiple flavours are "essentially" already
implemented in some sense via the fact that the x and p fields are
std::vectors. Beyond this, we would have to clarify how our conventions
(we follow the Jansen/Liu paper quite strictly) translate to the (I
guess) "Chroma conventions" used in QUDA, but I've done this for QPhiX
in the past so it should not be too big of a deal.

The combination of rational approx forces and multiple flavours probably
interfere a little, as I guess that the vector dimension of x and p is
actually intended for the different terms coming from the partial
fractions, right?

Another aspect which is on my mind is the move to generic_kernel and the
fact that some of the clover-related kernels are still CUDA-only as far
as I can see (and thus subject to change).

We don't have a clear plan yet but I wanted to ask if you see any major
show-stoppers along the way.

Many thanks in advance for any and all info / suggestions you can provide!

Cheers,
Bartek
```

-------------

Hi Bartek, Simone,

 

(Adding Dean to the thread who may have some thoughts, since he's been working on clover HMC in QUDA.)

 

    we are having some discussions within a subset of the ETMC about the

    work required to move QUDA to a point at which the library would be able

    to handle the performance-critical parts of an nf=2+1+1 twisted clover HMC.

 

    As far as I can tell, the first major modifications (beyond the

    substantial task of getting the non-degenerate twisted clover operator

    and the corresponding inverse clover field up and running, as required

    for an even-odd-preconditioned action) would be in computeCloverForce

    and its siblings.

 

Agreed. There’s also the required additions for non-deg TMC multigrid I guess.  Likely such additions are small, but probably need a bit of thought in implementation. 

 

    If I understand correctly, multiple flavours are "essentially" already

    implemented in some sense via the fact that the x and p fields are

    std::vectors. Beyond this, we would have to clarify how our conventions

    (we follow the Jansen/Liu paper quite strictly) translate to the (I

   guess) "Chroma conventions" used in QUDA, but I've done this for QPhiX

    in the past so it should not be too big of a deal.

 

The computeCloverForce code is certainly not the cleanest code in QUDA.  I don’t actually know what conventions it follows: I wrote this as a transliteration of the clover force code used in a MILC fork, for an RFP.  I got it working, and it gave a big speedup, so I was happy.  This code is lacking any real unit tests, and it wouldn’t surprise me if it’s bit rotted a bit in time.  It presently only support an “asymmetric” clover fermion action.  In an ideal world, we have this code cleaned up, documented, and supporting different preconditioning conventions, as well as twisted variants.  And of course, unit tests 😊

 

I added Dean to this discussion since he’s looking into adding an HMC algorithm into QUDA directly, as opposed to calling QUDA’s components through Chroma, MILC, tmLQCD, etc.  Your efforts and his may intersect, so it’s good that we’re all on the same page I think.

 

Do you use a smeared action?  QUDA’s support in this regard is also lacking.  Ideally we’d have some clean abstraction for computing the forces for different smeared actions etc.. instead of the hodgepodge we presently have.

 

    The combination of rational approx forces and multiple flavours probably

    interfere a little, as I guess that the vector dimension of x and p is

    actually intended for the different terms coming from the partial

    fractions, right?

 

Yes.  In principle they could come from different flavours as well as different partial fractions.

 

    Another aspect which is on my mind is the move to generic_kernel and the

    fact that some of the clover-related kernels are still CUDA-only as far

    as I can see (and thus subject to change).

 

Everything in QUDA is now in generic form with the exception of the kernels in coarse_op.cuh.  That’s on my to do list for the next week or two (I left that until last since it’s the hardest).  Apart from that, everything in QUDA goes though one of six “generic” kernel motifs.  There are still some other CUDA “hangovers” I’m working on removing, e.g., the use __CUDA_ARCH__ in general library code, and the exposure of CUB.  It’s very much my aim to get QUDA to compile completely using ISO C++ (e.g., C++17 standard parallelism) within in the next “few” months, and that will require that all remaining traces of CUDA are excised, or more precisely abstracted from the library.

 

    We don't have a clear plan yet but I wanted to ask if you see any major

    show-stoppers along the way.

 

No show stoppers.  Always glad to help folks working on QUDA.  😊

 

Cheers,

 

Kate.
----------------

Hi All,

Thank you Kate for the CC.

Bartek, Simone,

To elaborate on what Kate said, I'm currently writing a simple Leapfrog in QUDA. This will put all the force terms in place for more complicated variants of HMC with recursive sub-integrators, etc. My next immediate task is to bring the clover and wilson force routines up to spec so that they can handle all sorts of clover and preconditioning variants, and then of course tie everything together with momentum kernels. I have also tasked myself with adding recursive gauge smearing such as stout, nHEX, and nHYP, but I want a working leapfrog first.

As soon as I have a simple integrator for clover and wilson I will make a PR. I just got done with some ALCC proposals so i've not been writing code, but heading back into it full steam ahead now. Happy to help you guys, or just keep you informed of where I'm up to.

Dean

-----------

Hi,

sorry for the late reply. Yes, I worked on this, and my implementation was 99.9% finished, apart from a small and annoying bug that gave wrong results in one of the tests (Kate, now you mention the test implementation might be wrong, I hope that’s not the reason my tests were failing!). Even though I put a lot of effort on this, I think it’s not worth trying to rescue my work: it’s based on the old kernels that are quite error prone and difficult to understand.

I’m with Kate that you should try to base this on the generic kernels. This will save time, if not now, in the future, and you’ll have access to more optimizations implemented in the GK.

I’m bogged with work now, but once I finish with the B to D* project, I’d be very happy to lend a hand, if you need one.

Best,

Alex

------------
The warnings you’re seeing are due to some extra flags Kate added to the nvcc compile invocation for the generic kernels branch. They are nothing to worry about and will be removed upon merge.

For the HMC, you are right in that much of the HMC stuff would be a little out of place in QUDA. Indeed, I’ve anticipated this and I’m working out of a new QUDA directory named examples 
https://github.com/lattice/quda/tree/feature/hotqcd_correlators_gk_merged/examples I think that I’ll be able to add only computation functions and kernels to QUDA, and have a monomial constructor in the examples.

This directory will ship with QUDA but is completely independent of it. It will be a collection of example scripts demonstrating how to use QUDA as a stand alone physics library. I was motivated to do this because I’m writing high level Nc>3 physics code with stochastic LapH and it needs to be as performant as possible on GPU. Writing everything in native QUDA for both Nc=3 and higher is the optimal choice. This work (including the HMC) is spread across several branches so it can be reviewed more easily.

Recursive smearing for HMC will appear in a couple of months or so. I’ve implemented Gaussian fermion smearing in the above branch already.

One last thing: as more and more interface functions are added to QUDA, the interface_quda.cpp file becomes unwieldy. Here 
https://github.com/lattice/quda/tree/feature/hotqcd_correlators_gk_merged/lib/interface I’ve made a start on creating separate interfaces which will make things a lot neater.


