# References

## Method

1. Y. Wang, G. Zhang, S. Zhang, Y. Wang and X. Xie, *Analysis and simulation of multi-loop
   SQUID-based electric circuits with mesh-current method*, IEEE Transactions on Applied
   Superconductivity 30(8), 1601209 (2020).
   [doi:10.1109/TASC.2020.3024008](https://doi.org/10.1109/TASC.2020.3024008).
   The loop current formulation with a common closed loop law for normal and superconducting
   loops, on which this package is built.
2. K. S. Kundert, J. K. White and A. Sangiovanni-Vincentelli, *Steady-State Methods for
   Simulating Analog and Microwave Circuits*, Kluwer Academic Publishers, Boston (1990).
   The harmonic balance method as used in circuit simulation.
3. S. A. Maas, *Nonlinear Microwave and RF Circuits*, 2nd edition, Artech House, Norwood (2003).
4. J. C. Pedro, D. E. Root, J. Xu and L. C. Nunes, *Nonlinear Circuit Simulation and Modeling:
   Fundamentals for Microwave Design*, Cambridge University Press (2018).
5. J. Košata, J. del Pino, T. L. Heugel and O. Zilberberg, *HarmonicBalance.jl: A Julia suite
   for nonlinear dynamics using harmonic balance*, SciPost Physics Codebases 6 (2022).
   [doi:10.21468/SciPostPhysCodeb.6](https://doi.org/10.21468/SciPostPhysCodeb.6).
   Harmonic balance for driven nonlinear systems in Julia, with a harmonic expansion of the
   equations of motion and homotopy continuation to find every steady state.
6. J. Košata, *Nonlinear response and parametric amplification in driven dissipative quantum
   systems*, PhD thesis, ETH Zürich (2022). The theory behind HarmonicBalance.jl and the
   treatment of parametric amplification that the amplifier examples here follow.

## Software this package is built on

7. J. Bezanson, A. Edelman, S. Karpinski and V. B. Shah, *Julia: A fresh approach to numerical
   computing*, SIAM Review 59(1), 65–98 (2017).
8. Y. Ma, S. Gowda, R. Anantharaman, C. Laughman, V. Shah and C. Rackauckas, *ModelingToolkit:
   A composable graph transformation system for equation-based modeling*,
   [arXiv:2103.05244](https://arxiv.org/abs/2103.05244) (2021).
9. S. Gowda, Y. Ma, A. Cheli, M. Gwóźdź, V. B. Shah, A. Edelman and C. Rackauckas,
   *High-performance symbolic-numerics via multiple dispatch*, ACM Communications in Computer
   Algebra 55(3), 92–96 (2022). Symbolics.jl.
10. C. Rackauckas and Q. Nie, *DifferentialEquations.jl: A performant and feature-rich ecosystem
    for solving differential equations in Julia*, Journal of Open Research Software 5(1), 15 (2017).
11. A. Pal, F. Holtorf, A. Larsson, T. Loman, Utkarsh, F. Schäfer, Q. Qu, A. Edelman and
    C. Rackauckas, *NonlinearSolve.jl: High-performance and robust solvers for systems of
    nonlinear equations in Julia*, [arXiv:2403.16341](https://arxiv.org/abs/2403.16341) (2024).

## Related simulators

12. K. P. O'Brien and others, *JosephsonCircuits.jl: A frequency-domain simulator for
    Josephson-junction circuits*, [GitHub repository](https://github.com/kpobrien/JosephsonCircuits.jl) (2024).
13. J. A. Delport, K. Jackman, P. le Roux and C. J. Fourie, *JoSIM: Superconductor SPICE
    simulator*, IEEE Transactions on Applied Superconductivity 29(5), 1–5 (2019).
14. Whiteley Research Inc., *WRspice circuit simulator*, [http://www.wrcad.com/wrspice.html](http://www.wrcad.com/wrspice.html).
15. A. J. Kerman, *Efficient numerical simulation of complex Josephson quantum circuits*,
    [arXiv:2010.14929](https://arxiv.org/abs/2010.14929) (2020).

## Circuits in the examples

16. A. Roy and M. Devoret, *Introduction to parametric amplification of quantum signals with
    Josephson circuits*, Comptes Rendus Physique 17(7), 740–755 (2016). The parametric amplifier.
17. M. A. Castellanos-Beltran and K. W. Lehnert, *Widely tunable parametric amplifier based on a
    superconducting quantum interference device array resonator*, Applied Physics Letters 91(8),
    083509 (2007).
18. O. Naaman, T. White, M. A. Hassan, D. Slater, S. Mcilvane, E. Yeung and P. Krantz,
    *Modeling flux-quantizing Josephson junction circuits in Keysight ADS*,
    [arXiv:2408.07861](https://arxiv.org/abs/2408.07861) (2024). The rf-SQUID coupler.
19. J. Clarke and A. I. Braginski (editors), *The SQUID Handbook: Fundamentals and Technology of
    SQUIDs and SQUID Systems*, volume 1, Wiley-VCH, Weinheim (2004). The DC SQUID.
20. M. Tinkham, *Introduction to Superconductivity*, 2nd edition, McGraw-Hill, New York (1996).
