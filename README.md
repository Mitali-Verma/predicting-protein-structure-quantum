Predicting a protein’s three-dimensional structure from its amino acid sequence remains a
central challenge in molecular biology. While AI-based methods such as AlphaFold have
achieved remarkable success, they often struggle with sequences lacking known structural
homologs. Physics-based free modeling approaches offer greater accuracy in principle but
are computationally prohibitive on classical hardware.
Quantum computing offers a fundamentally different approach. By combining quantum
algorithms with coarse-grained lattice models, which discretize protein structures into
simplified representations, quantum processors can efficiently sample the vast
conformational landscape of proteins. However, the choice of lattice model significantly
impacts accuracy and resource demands. Tetrahedral lattices are efficient but too rigid to
model key secondary structures. In contrast, face-centered cubic (FCC) lattices provide
higher geometric fidelity, enabling more realistic folding patterns such as α-helices and
β-sheets, though at increased quantum resource cost.

We designed a quantum algorithm for protein structure prediction using a BCC lattice over standard tetrahedral and FCC lattices for optimal balance, with a focus on leveraging the capabilities of current IBM quantum hardware (Eagle R3, Heron R2)