# Mutation-induced change in Rab24-Mg²⁺GTP binding free energy

## Location of the workflow

The computational workflows for the bound and unbound states of Rab24 are stored in separate directories:

```
.
├── README.md
├── figures/
│   └── MD_workflow.png
├── GTPBound/       # workflow for the Rab24 in bound state
└── FreeProtein/    # workflow for Rab24 in unbound state
```

- **Bound Rab24 (Rab24-Mg²⁺GTP complex):** [`GTPBound/`](GTPBound)
- **Unbound Rab24:** [`FreeProtein/`](FreeProtein)

## Computational procedure

The calculation of binding free energy upon Q38P or S67L mutation was performed using the PMX software [[1]][ref1]–[[3]][ref3] and GROMACS software 2025.4 [[4]][ref4]. The equilibrated structure of WT Rab24-Mg²⁺GTP complex obtained after the 100 ns standard MD simulation served as the starting conformation for computing the ΔG<sub>bound</sub><sup>mutation</sup> value. To estimate the value of ΔG<sub>unbound</sub><sup>mutation</sup>, the same complex structure was used after removing GTP molecule and coordinated Mg²⁺ ion. The Amber99SB\*ILDN force field [[5]][ref5] was utilized to generate simulation parameters for Rab24 protein and the coordinated Mg²⁺. Meanwhile, the parameters for GTP molecule were adopted from Meagher et al. [[6]][ref6].

The initial step of binding free energy computation workflow involved the construction of hybrid structures and topologies for Rab24 when in bound (Rab24-Mg²⁺GTP) and unbound states. In these hybrid structures, Rab24 proteins carry both the WT and MT residues at the mutation site. The PMX software was used to generate these hybrid structures and topologies. In the subsequent step, both the Rab24-Mg²⁺GTP complex (bound state) and Rab24 protein alone (unbound state) were placed into dodecahedral simulation boxes with the minimum solute-box walls distance of 2.0 nm. The simulated systems were solvated with explicit TIP3P water molecules [[7]][ref7]. To achieve the net-charge neutralization and physiological ionic strength of the systems, an adequate number of Na⁺ and Cl⁻ ions was added to achieve a final concentration of 150 mM.

From this point onward, each of the four systems: Rab24-Mg²⁺GTP complex carrying the WT (WT, λ = 0) and MT (MT, λ = 1) amino acid states, as well as the unbound Rab24 protein in the WT (λ = 0) and MT (λ = 1) states was subjected to a three-stage MD simulation workflow as illustrated in the figure below.

![Computational workflow](figures/MD_workflow.png)

**Figure.** Illustration of computational workflow for evaluating the mutation-induced change in Rab24-Mg²⁺GTP binding free energy. The workflow comprises three stages. Stage 1 aims for equilibrating the structures of WT and MT Rab24 proteins in their bound and unbound states. Stage 2 focuses on extensive conformational sampling to generate representative structural ensembles for each system. In stage 3, multiple nonequilibrium forward and reverse alchemical transitions are performed on configurations extracted from the Stage 2 simulation trajectories. The schematic illustrating Stage 3 of the workflow was adapted and modified from figure 4 in the work of [[1]][ref1].




## References

1. Aldeghi, M., B.L. de Groot, and V. Gapsys, [Accurate calculation of free energy changes upon amino acid mutation][ref1]. *Computational Methods in Protein Evolution*, 2019. **1851**: p. 19-47.
2. Gapsys, V., et al., [pmx: Automated protein structure and topology generation for alchemical perturbations][ref2]. *J Comput Chem*, 2015. **36**(5): p. 348-54.
3. Gapsys, V. and B.L. de Groot, [pmx Webserver: A User Friendly Interface for Alchemistry][ref3]. *J Chem Inf Model*, 2017. **57**(2): p. 109-114.
4. Van Der Spoel, D., et al., [GROMACS: fast, flexible, and free][ref4]. *J Comput Chem*, 2005. **26**(16): p. 1701-18.
5. Hornak, V., et al., [Comparison of multiple Amber force fields and development of improved protein backbone parameters][ref5]. *Proteins*, 2006. **65**(3): p. 712-25.
6. Meagher, K.L., L.T. Redman, and H.A. Carlson, [Development of polyphosphate parameters for use with the AMBER force field][ref6]. *J Comput Chem*, 2003. **24**(9): p. 1016-25.
7. Mark, P. and L. Nilsson, [Structure and dynamics of the TIP3P, SPC, and SPC/E water models at 298 K][ref7]. *The Journal of Physical Chemistry A*, 2001. **105**(43): p. 9954-9960.
8. Ngo, Q.B. and A.H. Juffer, [Theoretical Investigations of a point mutation affecting H5 Hemagglutinin's receptor binding preference][ref8]. *Computational Biology and Chemistry*, 2024. **113**.
9. Yan, S., et al., [Sampling Performance of Multiple Independent Molecular Dynamics Simulations of an RNA Aptamer][ref9]. *ACS Omega*, 2020. **5**(32): p. 20187-20201.
10. Seeliger, D. and B.L. de Groot, [Protein thermostability calculations using alchemical free energy simulations][ref10]. *Biophys J*, 2010. **98**(10): p. 2309-16.
11. Berendsen, H.J.C., et al., [Molecular dynamics with coupling to an external bath][ref11]. *The Journal of Chemical Physics*, 1984. **81**: p. 3684-3690.
12. Parrinello, M. and A. Rahman, [Polymorphic transitions in single crystals: A new molecular dynamics method][ref12]. *Journal of Applied Physics*, 1981. **52**(12): p. 7182-7190.

<!-- Link definitions for the citations above. Keep this block in the file:
     without it the citations render as literal text such as [[1]][ref1]. -->

[ref1]: https://doi.org/10.1007/978-1-4939-8736-8_2
[ref2]: https://pmc.ncbi.nlm.nih.gov/articles/PMC4365728/
[ref3]: https://pubmed.ncbi.nlm.nih.gov/28181802/
[ref4]: https://pubmed.ncbi.nlm.nih.gov/16211538/
[ref5]: https://onlinelibrary.wiley.com/doi/abs/10.1002/prot.21123
[ref6]: https://pubmed.ncbi.nlm.nih.gov/12759902/
[ref7]: https://doi.org/10.1021/jp003020w
[ref8]: https://pubmed.ncbi.nlm.nih.gov/39216409/
[ref9]: https://pmc.ncbi.nlm.nih.gov/articles/PMC7439393/
[ref10]: https://pmc.ncbi.nlm.nih.gov/articles/PMC2872215/
[ref11]: https://doi.org/10.1063/1.448118
[ref12]: https://doi.org/10.1063/1.328693
