# kim_force KIM-API plugin WIP

KIM API portable models for HOOMD-Blue v0.1

- SW working for simple system

TODO:
- NL for ghost atoms 
- Understand NL for HOOMD, are they MIC?
- Rename? HOOMD-KIM, Klue
- API refine

Instructions:

```bash
cmake -S kim_force -B kim_force/build -DHOOMD_DIR=$CONDA_PREFIX/lib/python3.9/site-packages -DKIM-API_DIR=/opt/kim_api/install/share/cmake/kim-api
cmake --build kim_force/build
cmake --install kim_force/build --prefix "$CONDA_PREFIX"
python examples/run_kim_force.py
```