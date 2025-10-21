# hoomd-kim KIM-API plugin

> PARTIAL SUPPORT: Most physics based models are supported from KIM-API, but due to ghost atoms issues, TorchML based model support is yet to be enabled.

This package provides support for running OpenKIM portable models with HOOMD-blue on the CPU (no GPU support yet).

## Instructions:

To install

```bash
git clone https://github.com/ipcamit/kim_force
cmake -S kim_force -B kim_force/build -DHOOMD_DIR=/path/to/hoomd -DKIM-API_DIR=/path/to/kim-api
cmake --build kim_force/build
cmake --install kim_force/build --prefix /path/to/correct/hoomd/prefix
python examples/run_kim_model.py
```

for example, if you are within a conda env, and using KIM-API installed at `/opt/kim_api/install` location, the commands look like below:

```bash
git clone https://github.com/ipcamit/kim_force
cmake -S kim_force -B kim_force/build -DHOOMD_DIR=$CONDA_PREFIX/lib/python3.9/site-packages -DKIM-API_DIR=/opt/kim_api/install/share/cmake/kim-api
cmake --build kim_force/build
cmake --install kim_force/build --prefix "$CONDA_PREFIX"
python examples/run_kim_model.py
```

## Example usage:
After installation, import the `KIMModel` from `hoomd.kim` and initialize it with particle filter and model name, along with 
the neighbor list.

```python
from hoomd.kim import KIMModel

force = KIMModel(filter=hoomd.filter.All(), model="MODEL_NAME", nlist=cell)
```

see `examples/run_kim_model.py` for more details.
