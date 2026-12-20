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
