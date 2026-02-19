
protein.py
Page
1
/
1
100%
import numpy as np
from itertools import combinations, permutations
from typing import List, Tuple, Dict
import warnings
warnings.filterwarnings('ignore')

# Qiskit imports
from qiskit import QuantumCircuit, QuantumRegister, ClassicalRegister
from qiskit.circuit import ParameterVector
from qiskit_aer import AerSimulator
# Remove the problematic imports - we'll use AerSimulator directly
from qiskit.quantum_info import SparsePauliOp
from scipy.optimize import minimize
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D

# ============================================================================
# PART 1: BCC LATTICE MODEL
# ============================================================================

class BCCLattice:
    """Body-Centered Cubic Lattice for Protein Folding"""
    
    def __init__(self):
        """Initialize BCC lattice with 8 neighbor directions"""
        self.moves = [
            (-1, 0, 0),   # Left
            (1, 0, 0),    # Right
            (0, -1, 0),   # Back
            (0, 1, 0),    # Forward
            (0, 0, -1),   # Down
            (0, 0, 1),    # Up
            (1, 1, 1),    # Diagonal +
            (-1, -1, -1)  # Diagonal -
        ]
        
    def get_moves(self) -> List[Tuple[int, int, int]]:
        """Return all 8 possible BCC moves"""
        return self.moves
    
    def is_valid_position(self, pos: Tuple[int, int, int]) -> bool:
        """Check if position is valid (within bounds)"""
        x, y, z = pos
        # Allow reasonable bounds
        return -10 <= x <= 10 and -10 <= y <= 10 and -10 <= z <= 10
    
    def distance(self, pos1: Tuple[int, int, int], 
                 pos2: Tuple[int, int, int]) -> float:
        """Calculate Euclidean distance between two positions"""
        return np.sqrt(sum((a - b) ** 2 for a, b in zip(pos1, pos2)))


class ProteinConformation:
    """Represents a protein conformation on BCC lattice"""
    
    def __init__(self, sequence: str, lattice: BCCLattice):
        """
        Initialize protein conformation
        
        Args:
            sequence: Amino acid sequence (1-letter code)
            lattice: BCCLattice instance
        """
        self.sequence = sequence
        self.seq_len = len(sequence)
        self.lattice = lattice
        self.positions = [(0, 0, 0)]  # Start at origin
        self.n_moves = self.seq_len - 1
        self.n_qubits = self.n_moves * 3  # 3 qubits per move
        
    def encode_sequence_types(self) -> np.ndarray:
        """
        Encode sequence into hydrophobic/polar/charged types
        
        Categories:
        0: Hydrophobic (A, L, I, V, M, F, W, P)
        1: Polar (S, T, N, Q, C)
        2: Charged+ (K, R, H)
        3: Charged- (D, E)
        4: Special (G)
        """
        hydrophobic = set('ALIVMFWP')
        polar = set('STNCG')
        charged_pos = set('KRH')
        charged_neg = set('DE')
        
        types = []
        for aa in self.sequence:
            if aa in hydrophobic:
                types.append(0)
            elif aa in polar:
                types.append(1)
            elif aa in charged_pos:
                types.append(2)
            elif aa in charged_neg:
                types.append(3)
            else:  # Special case
                types.append(4)
        
        return np.array(types)
    
    def decode_bitstring(self, bitstring: str) -> List[Tuple[int, int, int]]:
        """
        Decode bitstring (from quantum measurement) to positions
        
        Args:
            bitstring: Binary string of length 3*(seq_len-1)
        
        Returns:
            List of 3D positions or None if invalid
        """
        positions = [(0, 0, 0)]  # Start at origin
        
        for i in range(1, self.seq_len):
            # Extract 3-qubit move index
            start_idx = (i - 1) * 3
            end_idx = start_idx + 3
            move_bits = bitstring[start_idx:end_idx]
            move_idx = int(move_bits, 2)  # Binary to decimal
            
            # Get move vector
            move = self.lattice.get_moves()[move_idx]
            
            # Calculate new position
            current_pos = positions[-1]
            new_pos = (
                current_pos[0] + move[0],
                current_pos[1] + move[1],
                current_pos[2] + move[2]
            )
            
            # Check validity: self-avoiding walk
            if new_pos in positions:
                return None  # Invalid conformation
            
            if not self.lattice.is_valid_position(new_pos):
                return None
            
            positions.append(new_pos)
        
        return positions
    
    def is_valid_conformation(self, positions: List[Tuple[int, int, int]]) -> bool:
        """Check if conformation is valid (self-avoiding walk)"""
        if positions is None:
            return False
        return len(positions) == len(set(positions))


# ============================================================================
# PART 2: HAMILTONIAN DESIGN
# ============================================================================

class ProteinHamiltonian:
    """Construct energy Hamiltonian for protein folding"""
    
    # Simplified Miyazawa-Jernigan interaction matrix
    # For 5 residue types: H=Hydrophobic, P=Polar, +, -, Special
    MJ_MATRIX = np.array([
        [-1.56, -0.98, -0.78, -0.88, -1.10],  # Hydrophobic
        [-0.98, -0.45, -0.67, -0.55, -0.89],  # Polar
        [-0.78, -0.67, -0.85, -0.92, -0.76],  # Charged+
        [-0.88, -0.55, -0.92, -0.95, -0.81],  # Charged-
        [-1.10, -0.89, -0.76, -0.81, -1.12]   # Special
    ])
    
    CONTACT_DISTANCE = 2.5  # Contact threshold on lattice
    
    def __init__(self, protein: ProteinConformation):
        """Initialize Hamiltonian for given protein"""
        self.protein = protein
        self.seq_types = protein.encode_sequence_types()
    
    def compute_contact_energy(self, 
                              positions: List[Tuple[int, int, int]]) -> float:
        """
        Compute contact interaction energy (Miyazawa-Jernigan)
        
        Args:
            positions: List of 3D positions
        
        Returns:
            Sum of interaction energies
        """
        if not self.protein.is_valid_conformation(positions):
            return float('inf')
        
        energy = 0.0
        
        # Only count residues that are not neighbors
        for i in range(len(positions)):
            for j in range(i + 2, len(positions)):
                # Check contact distance
                dist = self.protein.lattice.distance(
                    positions[i], positions[j]
                )
                
                if dist <= self.CONTACT_DISTANCE:
                    # Contact! Add interaction energy
                    energy += self.MJ_MATRIX[
                        self.seq_types[i], self.seq_types[j]
                    ]
        
        return energy
    
    def compute_excluded_volume_energy(self,
                                      positions: List[Tuple[int, int, int]]) -> float:
        """
        Compute excluded volume penalty (hard constraint)
        
        Returns:
            0 if valid conformation, large penalty if overlapping
        """
        if not self.protein.is_valid_conformation(positions):
            return 1000.0  # Large penalty
        return 0.0
    
    def compute_total_energy(self,
                            positions: List[Tuple[int, int, int]]) -> float:
        """Compute total energy of conformation"""
        if positions is None or not self.protein.is_valid_conformation(positions):
            return float('inf')
        
        contact_energy = self.compute_contact_energy(positions)
        excluded_volume = self.compute_excluded_volume_energy(positions)
        
        total = contact_energy + excluded_volume
        return total
    
    def energy_function(self, bitstring: str) -> float:
        """
        Energy function wrapper for optimization
        
        Args:
            bitstring: Binary string encoding conformation
        
        Returns:
            Total energy (to be minimized)
        """
        positions = self.protein.decode_bitstring(bitstring)
        return self.compute_total_energy(positions)


# ============================================================================
# PART 3: QUANTUM CIRCUITS
# ============================================================================

class ProteinVQECircuit:
    """Variational quantum eigensolver ansatz for protein folding"""
    
    def __init__(self, n_qubits: int, n_layers: int = 5):
        """
        Initialize VQE ansatz
        
        Args:
            n_qubits: Number of qubits (3 * (protein_length - 1))
            n_layers: Depth of ansatz (5-8 typical)
        """
        self.n_qubits = n_qubits
        self.n_layers = n_layers
        self.n_params = n_qubits * n_layers * 2  # θ and φ parameters
    
    def create_circuit(self, params: np.ndarray) -> QuantumCircuit:
        """
        Create parameterized quantum circuit
        
        Args:
            params: Parameter vector of length n_params
        
        Returns:
            QuantumCircuit with bound parameters
        """
        qc = QuantumCircuit(self.n_qubits, name='ProteinVQE')
        
        # Reshape parameters
        params = params.reshape(self.n_layers, self.n_qubits, 2)
        
        for layer in range(self.n_layers):
            # Rotation layer
            for i in range(self.n_qubits):
                qc.ry(params[layer, i, 0], i)
            
            # Entanglement layer (CX ladder)
            for i in range(self.n_qubits - 1):
                qc.cx(i, i + 1)
            
            # Wrap-around entanglement
            if self.n_qubits > 2:
                qc.cx(self.n_qubits - 1, 0)
            
            # Second rotation layer
            for i in range(self.n_qubits):
                qc.ry(params[layer, i, 1], i)
        
        # Measurement
        qc.measure_all()
        
        return qc
    
    def sample_circuit(self, params: np.ndarray, 
                      shots: int = 1000) -> Dict[str, float]:
        """
        Sample from circuit and return measurement distribution
        
        Args:
            params: Parameter vector
            shots: Number of shots
        
        Returns:
            Dictionary of bitstring -> probability
        """
        circuit = self.create_circuit(params)
        
        # Simulate using AerSimulator
        simulator = AerSimulator()
        transpiled = circuit
        job = simulator.run(transpiled, shots=shots)
        result = job.result()
        counts = result.get_counts()
        
        # Convert to probabilities
        probs = {bitstring: count / shots for bitstring, count in counts.items()}
        return probs


# ============================================================================
# PART 4: CLASSICAL OPTIMIZATION
# ============================================================================

class ProteinFoldingOptimizer:
    """Classical optimizer for protein folding"""
    
    def __init__(self, protein: ProteinConformation, 
                 hamiltonian: ProteinHamiltonian):
        """Initialize optimizer"""
        self.protein = protein
        self.hamiltonian = hamiltonian
        self.vqe_circuit = ProteinVQECircuit(
            n_qubits=protein.n_qubits,
            n_layers=5
        )
        self.iteration_count = 0
    
    def objective_function(self, params: np.ndarray) -> float:
        """
        Objective function for classical optimizer
        
        Strategy: Sample circuit, compute average energy
        """
        self.iteration_count += 1
        
        # Sample from VQE circuit
        probs = self.vqe_circuit.sample_circuit(params, shots=500)
        
        # Compute average energy
        avg_energy = 0.0
        valid_count = 0
        for bitstring, prob in probs.items():
            energy = self.hamiltonian.energy_function(bitstring)
            if energy != float('inf'):
                avg_energy += prob * energy
                valid_count += 1
        
        # Print progress
        if self.iteration_count % 10 == 0:
            print(f"  Iteration {self.iteration_count}: Energy = {avg_energy:.4f}")
        
        return avg_energy
    
    def optimize(self, n_iterations: int = 50) -> Tuple[np.ndarray, float]:
        """
        Run classical optimization
        
        Args:
            n_iterations: Number of optimization steps
        
        Returns:
            (optimal_parameters, minimum_energy)
        """
        # Initial random parameters
        x0 = np.random.randn(self.vqe_circuit.n_params) * 0.1
        
        # Use scipy optimizer
        result = minimize(
            self.objective_function,
            x0,
            method='COBYLA',
            options={'maxiter': n_iterations, 'rhobeg': 1.0}
        )
        
        return result.x, result.fun
    
    def extract_optimal_conformation(self, 
                                    params: np.ndarray) -> Tuple[List, float]:
        """
        Extract best conformation from optimized parameters
        
        Args:
            params: Optimized parameters
        
        Returns:
            (optimal_positions, energy)
        """
        # Sample many times to get best bitstring
        probs = self.vqe_circuit.sample_circuit(params, shots=5000)
        
        # Find best valid conformation
        best_energy = float('inf')
        best_positions = None
        
        for bitstring, prob in sorted(probs.items(), 
                                     key=lambda x: -x[1])[:100]:
            positions = self.protein.decode_bitstring(bitstring)
            
            if self.protein.is_valid_conformation(positions):
                energy = self.hamiltonian.compute_total_energy(positions)
                if energy < best_energy:
                    best_energy = energy
                    best_positions = positions
        
        return best_positions, best_energy


# ============================================================================
# PART 5: VISUALIZATION & ANALYSIS
# ============================================================================

def visualize_protein_structure(positions: List[Tuple[int, int, int]],
                               sequence: str,
                               title: str = "Protein Conformation"):
    """
    Visualize protein structure in 3D
    
    Args:
        positions: List of 3D positions
        sequence: Amino acid sequence
        title: Plot title
    """
    if positions is None:
        print("Cannot visualize: Invalid conformation")
        return
    
    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(111, projection='3d')
    
    # Extract coordinates
    x = [p[0] for p in positions]
    y = [p[1] for p in positions]
    z = [p[2] for p in positions]
    
    # Plot backbone
    ax.plot(x, y, z, 'b-', linewidth=2, label='Backbone')
    
    # Plot residues (colored by type)
    colors = []
    for aa in sequence:
        if aa in 'ALIVMFWP':  # Hydrophobic
            colors.append('red')
        elif aa in 'STNCG':  # Polar
            colors.append('blue')
        elif aa in 'KRH':  # Charged+
            colors.append('green')
        elif aa in 'DE':  # Charged-
            colors.append('yellow')
        else:
            colors.append('gray')
    
    # Scatter plot of residues
    ax.scatter(x, y, z, c=colors, s=200, alpha=0.7, marker='o')
    
    # Labels
    for i, (xi, yi, zi) in enumerate(positions):
        ax.text(xi, yi, zi, sequence[i], fontsize=8)
    
    ax.set_xlabel('X')
    ax.set_ylabel('Y')
    ax.set_zlabel('Z')
    ax.set_title(title)
    
    # Legend
    from matplotlib.patches import Patch
    legend_elements = [
        Patch(facecolor='red', label='Hydrophobic'),
        Patch(facecolor='blue', label='Polar'),
        Patch(facecolor='green', label='Charged+'),
        Patch(facecolor='yellow', label='Charged-'),
    ]
    ax.legend(handles=legend_elements)
    
    plt.tight_layout()
    return fig


# ============================================================================
# MAIN EXECUTION
# ============================================================================

def main():
    """Main execution: Run protein folding pipeline"""
    
    print("=" * 70)
    print("QUANTUM PROTEIN FOLDING - BCC LATTICE MODEL")
    print("Cleveland Clinic Quantum Hackathon Submission")
    print("=" * 70)
    
    # Example protein sequence
    sequence = "AKEFGHP"  # 7 residues
    print(f"\nProtein sequence: {sequence}")
    print(f"Sequence length: {len(sequence)} residues")
    
    # Initialize
    lattice = BCCLattice()
    protein = ProteinConformation(sequence, lattice)
    hamiltonian = ProteinHamiltonian(protein)
    optimizer = ProteinFoldingOptimizer(protein, hamiltonian)
    
    print(f"\nQuantum Circuit Parameters:")
    print(f"  - Number of qubits: {protein.n_qubits}")
    print(f"  - VQE layers: 5")
    print(f"  - Total parameters: {optimizer.vqe_circuit.n_params}")
    
    # Run optimization
    print(f"\nRunning VQE optimization (50 iterations)...")
    opt_params, min_energy = optimizer.optimize(n_iterations=50)
    
    print(f"\nOptimization Complete!")
    print(f"  - Minimum energy: {min_energy:.4f} MJ units")
    
    # Extract conformation
    opt_conf, opt_energy = optimizer.extract_optimal_conformation(opt_params)
    
    if opt_conf:
        print(f"\nOptimal Conformation (BCC Lattice):")
        for i, (pos, aa) in enumerate(zip(opt_conf, sequence)):
            print(f"  Residue {i+1} ({aa}): {pos}")
        
        print(f"\nEnergy Analysis:")
        contact_energy = hamiltonian.compute_contact_energy(opt_conf)
        print(f"  - Contact energy: {contact_energy:.4f}")
        print(f"  - Total energy: {opt_energy:.4f}")
        
        # Visualization
        print(f"\nGenerating visualization...")
        fig = visualize_protein_structure(
            opt_conf, 
            sequence,
            title=f"Optimal Protein Structure: {sequence}\n(Energy: {opt_energy:.2f})"
        )
        plt.savefig('protein_structure_bcc.png', dpi=150, bbox_inches='tight')
        print(f"  - Saved to: protein_structure_bcc.png")
        plt.show()
    else:
        print("\nWarning: Could not find valid conformation")
    
    print("\n" + "=" * 70)
    print("Submission Complete!")
    print("=" * 70)


if __name__ == "__main__":
    main()
Displaying protein.py.