import numpy as np
rng = np.random.default_rng()


print ("Welcome! We will be simulating an FRC with 68 degrees between bonds\n")


b = float(input("What's the length of the real monomer?\n"))
N = int(input("How many real monomers will your polymer have?\n"))
th = float(input("How many degrees between bonds?"))
filename = input("What file name do you want?\n")
slides_number = input("How many slides do you want?\n")
steps_per_slide = input("How many steps per slide do you want?\n")
traj = []
th = np.radians(th)
c, s = np.cos(th/2), np.sin(th/2)
pair = np.array([[c, s, 0.0], [c, -s, 0.0]])
u = np.tile(pair, (N//2, 1)) * b
u = u / np.linalg.norm(u,axis=1,keepdims=True)
u = u*b
pos = np.vstack([[0, 0, 0], np.cumsum(u, axis=0)])
traj.append(pos)
eps = np.radians(10)

def rodrigues_matrix(k, theta):
	"""Rotation matrix for angle theta about unit axis k."""
	k = np.asarray(k, dtype=float)
	k = k / np.linalg.norm(k)
	K = np.array([[    0, -k[2],  k[1]],
	              [ k[2],     0, -k[0]],
	              [-k[1],  k[0],     0]])
	return np.eye(3) + np.sin(theta) * K + (1 - np.cos(theta)) * (K @ K)


for i in range (int(slides_number)):
	for j in range(int(steps_per_slide)):
		nudged_vector = rng.integers(1, N)
		nudge_angle = eps * rng.normal()
		rodr = rodrigues_matrix(u[nudged_vector-1],nudge_angle)
		u [nudged_vector:] = u [nudged_vector:] @ rodr.T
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