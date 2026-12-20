import numpy as np
import matplotlib.pyplot as plt
rng = np.random.default_rng()


def rodrigues_matrix(k, theta):
	"""Rotation matrix for angle theta about unit axis k."""
	k = np.asarray(k, dtype=float)
	k = k / np.linalg.norm(k)
	K = np.array([[    0, -k[2],  k[1]],
	              [ k[2],     0, -k[0]],
	              [-k[1],  k[0],     0]])
	return np.eye(3) + np.sin(theta) * K + (1 - np.cos(theta)) * (K @ K)

print ("Welcome! We will be collecting correlation data. \n")


b = 1 #float(input("What's the length of a monomer?\n"))
N = int(input("How many graphs do you want to see?\n")) + 1
theta = int (input("What interbond angle do you want?\n"))
polymers_sampled = int (input("How many polymers do you want sampled?\n"))
bins_in_plot = int (input("How many bins in the plot do you want?\n"))

theta = np.deg2rad(theta)
#filename = input("What file name do you want?\n")
#slides_number = input("How many slides do you want?\n")
#steps_per_slide = input("How many steps per slide do you want?\n")
traj = []



def random_perpendicular_unit_vector(k):
    k = np.asarray(k, dtype=float)
    k = k / np.linalg.norm(k)

    v = np.zeros(3)
    v[np.argmin(np.abs(k))] = 20

    vv = np.cross(k, v)
    vv = vv / np.linalg.norm(vv)

    return vv


def makefrc():
	u = rng.normal (size=(1,3))
	u = u / np.linalg.norm(u,axis=1,keepdims=True)
	for i in range (N-1):
		vv = random_perpendicular_unit_vector(u[i])
		random_degrees = rng.uniform(0,360)
		alpha = np.deg2rad(random_degrees)
		R = rodrigues_matrix(u[i], alpha)
		vv = R@vv
		vv = vv / np.linalg.norm(vv)
		new_u = np.cos(theta)*u[i] + np.sin(theta)*vv
		u = np.vstack((u, new_u))
	u = u*b
	return u


cosines_k = [[] for _ in range(N-1)]

for q in range (polymers_sampled):
	u = makefrc()
	for i in range (N-1):
		cos_theta = np.dot(u[0], u[i+1]) / (np.linalg.norm(u[0]) * np.linalg.norm(u[i+1]))
		cosines_k[i].append(cos_theta)

#cosines_k[0] will contain all cosines between bonds 1 and 2. cosines_k[4] will contain between 1 and 6. last row is cosines_k[8], between 1 and 10

	


#u = u / np.linalg.norm(u,axis=1,keepdims=True)
#u = u*b
"""pos = np.vstack([[0, 0, 0], np.cumsum(u, axis=0)])
traj.append(pos)
eps = 0.3

for i in range (int(slides_number)):
	for j in range(int(steps_per_slide)):
		nudged_vector = rng.integers(N)
		nudge_force = eps * rng.normal(size=3)
		u[nudged_vector] = u[nudged_vector]+nudge_force
		u[nudged_vector] = b*u[nudged_vector]/np.linalg.norm(u[nudged_vector],keepdims=True)
	pos = np.vstack([[0, 0, 0], np.cumsum(u, axis=0)])
	traj.append(pos)


traj = np.array(traj)

with open(filename + ".pdb", "w") as f:
	for m, pos in enumerate(traj, start=1):
		f.write(f"MODEL     {m:4d}\n")
		for i, p in enumerate(pos, start=1):
			f.write(f"ATOM  {i:5d}  C   UNK A{i:4d}    {p[0]:8.3f}{p[1]:8.3f}{p[2]:8.3f}  1.00  0.00           C\n")
		f.write("ENDMDL\n")
	for i in range(1, len(traj[0])):
		f.write(f"CONECT{i:5d}{i+1:5d}\n")
	f.write("END\n")

	"""





cols = 5
rows = int(np.ceil((N - 1) / cols))

fig, axes = plt.subplots(
    rows, cols,
    figsize=(18, 4 * rows),
    squeeze=False
)

fig.suptitle(
    f"Probability distributions of cosines between bonds "
    r"$\mathbf{v}_1$ and $\mathbf{v}_{2+k}$" + "\n"
    f"FRC bond angle: {np.rad2deg(theta):g} degrees | "
    f"Polymers sampled: {polymers_sampled} | "
    f"Bins: {bins_in_plot}",
    fontsize=14
)

for k, ax in enumerate(axes.flat):
    if k < len(cosines_k):
        ax.hist(
            cosines_k[k],
            bins=bins_in_plot,
            range=(-1, 1),
            density=True
        )
        ax.set_title(f"k = {k}")
        ax.set_xlabel(r"$\cos X$")
        ax.set_ylabel(r"$P(\cos X, k)$")
    else:
        ax.set_visible(False)

plt.tight_layout(rect=[0, 0, 1, 0.90])
plt.show()

