# PyLuc v1.8

Luciferase bioluminescence analysis tool with a Tkinter GUI.

## Installation

This code was run using [Miniforge](https://github.com/conda-forge/miniforge). 

With this installed, you can run in your directory.

```bash
conda env create -f pyluc_env_basic.yml
conda activate pyluc_env
```

## Run

```bash
python PyLuc_Run_v1.8.py
```

Or open `PyLuc_Run_v1.8.py` in an IDE (e.g. VSCode) and run it from there.

## Usage

1. Load your data file via the GUI file dialog.
2. Annotate and configure analysis parameters in the interface.
3. Close the window to save results — output is written to an `_annotation.xlsx` file in the same folder as the input.
