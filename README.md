# EMI High-Order Operator-Splitting

This repository serves as a workbench for exploring the application of high-order operator-splitting methods to the cardiac EMI (Extracellular-Membrane-Intracellular) model.

### 🔹 Meshes

The `meshes/` folder contains `.geo` files for generating meshes required for the experiments. To generate a mesh, use the following command:

```sh
gmsh -<dim> <file_name>.geo -o <output_file_name>.msh
```
