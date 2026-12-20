# Freely Rotating Chain

Monte Carlo simulation for a Freely Rotating Chain model. A simple coding project used to get a better insight during independent study of polymer physics and get comfortable with numpy and matplotlib. Rotations, chain construction and sampling are implemented directly rather than called from a library, purely for practice.

This project splits in two parts.

## 1. Equilibration — `equilibration_frc.py`

A simple Monte Carlo simulation that generates a trajectory of a freely rotating chain (with custom inputs), starting from a maximally extended planar zigzag. Each step picks one bond and rotates the whole downstream tail about the preceding bond axis, which leaves every bond angle (θ) untouched and changes only torsions (φ), producing a random walk that eventually reaches the ideal-chain result

⟨R²⟩ = C∞ N b²


C∞ = (1 + cos θ) / (1 − cos θ)

The output is rendered as a `.pdb` file that can be watched directly as a trajectory slideshow in software like UCSF ChimeraX.

![](equilibration_frc.png)

## 2. Bond correlations — `correlation_transfer.py`

Bond vector correlation, with cos θ passed along per bond as in

⟨r_i · r_j⟩ = l² (cos θ)^|i−j|

(Rubinstein & Colby, *Polymer Physics*, §2.3, eq. 2.20), is scrutinised to see how skewed the distribution of vectors actually is at each distance between monomers. From k = 4 onwards distributions become smooth and monotonic, with k = 1 and k = 2 showing interesting "thrashing" within the graph, neatly exemplifying how constrained the sets of available positions for the vectors are.

![](correlation_transfer.png)
