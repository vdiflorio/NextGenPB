# scripts

## vtu2grid.py: potential map on a uniform grid (OpenDX or Gaussian cube)

NextGenPB writes the potential on the nodes of its adaptive octree, as VTU
files. `vtu2grid.py` puts it on a uniform grid, as OpenDX (`.dx`, APBS layout)
or Gaussian cube (`.cube`), without resampling the solution:

- where a grid point is a mesh node, it gets the nodal value;
- elsewhere (far from the molecule, where the cells are larger) it gets the
  value of the piecewise trilinear (Q1) FEM solution in the cell that holds
  it, from the 8 vertices of the cell.

The script reports which points are which, and it stops if points of the
uniform region are not mesh nodes. It needs Python 3 and numpy; the VTU files
are read directly, without VTK.

### 1. Run NextGenPB with a potential map

In the `.prm` file:

```
[mesh]
mesh_shape  = 0
rand_center = 0      # the mesh centre stays at the bounding-box midpoint
scale       = 2      # spacing 1/scale = 0.5 AA in the uniform region
perfil1     = 0.5    # size of the uniform region (see "Choosing the mesh")
[../]

[model]
map_type      = vtu
potential_map = 1    # writes potential_map_*.vtu and total_potential_map.pvtu
[../]
```

### 2. Convert

In the folder of the run:

```
python3 vtu2grid.py --pqr mol.pqr -o pot.dx                           # 129^3 points, h = 1 AA
python3 vtu2grid.py --pqr mol.pqr --scale 2 --length 128 -o pot.dx    # 257^3 points, h = 0.5 AA
python3 vtu2grid.py --pqr mol.pqr --scale 2 --length 80  -o pot.cube  # Gaussian cube
```

The format comes from the extension of `-o`, or from `--format`. Without VTU
arguments the script reads `potential_map_*.vtu` in the current folder; a
`.pvtu` file, a list of `.vtu` pieces or a glob pattern can also be given.

### Options

| option | meaning | default |
|---|---|---|
| `vtu ...` | `.pvtu`, `.vtu` pieces or glob pattern | `potential_map_*.vtu` |
| `--pqr FILE` | molecule of the run: the grid centre is the midpoint of the bounding box of the atom centres; the atoms also go in the cube file | |
| `--center X Y Z` | grid centre [AA], instead of the PQR centre | |
| `--scale S` | grid points per AA, spacing h = 1/S | 1 |
| `--length L` | box side [AA]; points per side = L*S + 1 (L*S must be an integer) | 128 |
| `--dime NX NY NZ` | points per side, instead of `--length` | |
| `--format dx\|cube` | output format | from `-o` |
| `-o FILE` | output file | `potential.dx` |
| `--hmap FILE` | also write, on the same grid, the edge [AA] of the cell used at each point (0 = nodal value) | |
| `--units kT\|kcal` | kT/e, or kcal/(mol e) at temperature `--T` | kT |
| `--T K` | temperature for `--units kcal` (use the T of the run) | 298.15 |
| `--allow-interp` | accept grid points of the uniform region that are not mesh nodes | off |
| `--tol` | geometric tolerance, fraction of h | 1e-6 |

`--pqr` or `--center` is required.

### When the grid points are mesh nodes

In the uniform region the mesh nodes lie at `centre + i / scale_mesh` and the
grid points at `centre + i / scale_grid`. The grid points are mesh nodes when:

1. **the centres are the same.** This is the default with `--pqr`: with
   `mesh_shape = 0` and `rand_center = 0` NextGenPB centres the mesh on the
   midpoint of the bounding box of the atom centres, the point APBS uses for
   `gcent mol 1`;
2. **`scale_mesh / scale_grid` is an integer.** A mesh at `scale = 2` works
   with a grid at `--scale 1` (1 AA) or `--scale 2` (0.5 AA), not with
   `--scale 4`.

Otherwise the script stops:

```
ERROR: N points of the uniform region (cells of 0.5 AA) are not mesh nodes: the grid is not aligned with the mesh.
```

and `--allow-interp` writes the grid anyway, with Q1 values at those points.

### Output summary

For example, with a mesh at `scale 2`, `perfil1 0.8` and a grid of 129^3
points at 1 AA:

```
mesh nodes : 233709 / 2146689 points (10.9 %), nodal value, no interpolation
  in cells of  2.000 AA : 86812 points (Q1 value of the cell)
  in cells of  4.000 AA : 173436 points (Q1 value of the cell)
  in cells of  8.000 AA : 363734 points (Q1 value of the cell)
  in cells of 16.000 AA : 1190790 points (Q1 value of the cell)
  in cells of 32.000 AA : 98208 points (Q1 value of the cell)
max |diff| between cells sharing a point: 5.866e-11 (Q1 continuity)
```

- `mesh nodes`: the grid points with nodal values.
- `in cells of`: the size of the cells the other points take their value from.
- The last line compares the values that different cells give at the same
  point, hanging nodes included. It stays at round-off level; a large value
  means a corrupted map.

`--hmap` writes the same information point by point.

### Choosing the mesh

The grid box (`--length`) is usually much larger than the molecule, while the
uniform region of the mesh is set by `perfil1` in `[mesh]`: outside it the
cells double in size up to the domain boundary. Grid points beyond the uniform
region take their value from these coarser cells, which are too coarse where
the potential still varies: with 50 mM salt the Debye length is about
13.6 AA, against cells of 8 to 16 AA. A lower `perfil1` extends the uniform
region; once it covers the whole grid box, every point gets a nodal value, at
the cost of a much larger mesh.

### Units and file formats

- **Units.** `phi` is in kT/e, as in APBS. `--units kcal` multiplies by R*T.
- **`.dx`.** APBS layout: `origin` and `delta` in AA, values with z fastest,
  3 per line.
- **`.cube`.** Gaussian layout: lengths in Bohr; one line per atom of `--pqr`,
  with the atomic number guessed from the atom name (an ion when the residue
  name equals the atom name, so `CA` in residue `CA` is calcium); values with
  z fastest, 6 per line, each z-row on new lines. Without `--pqr` a single
  dummy atom is written.

### Errors

| message | cause | fix |
|---|---|---|
| `grid points are outside the NextGenPB domain` | the grid box is larger than the computational domain | lower `perfil2` in `[mesh]`, or use a smaller `--length` |
| `points of the uniform region ... are not mesh nodes` | grid not aligned with the mesh | use the PQR centre and an integer `scale_mesh / scale_grid`; check `rand_center = 0` |
| `cells are not 8-node voxels` / `no raw appended data` | the file is not a NextGenPB VTU | use the `potential_map_*.vtu` files written by NextGenPB |
