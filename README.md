[README.md](https://github.com/user-attachments/files/36129582/README.md)
# GenoMiner

Pulls Ensembl VEP (including AlphaMissense, SIFT, PolyPhen, CADD, SpliceAI), gnomAD, UniProt, GTEx, STRING, ClinVar, HPO, OMIM cross-references, and AlphaGenome Atlas scores for a variant or gene.

**Research use only.** Always verify findings with primary sources and clinical guidelines.

## Requirements

- Python 3.11 or newer (3.12 or 3.13 recommended).  
  **Do not use Python 3.15** — many scientific packages (including dependencies of `alphagenome`) do not yet have wheels for it and fail to build.
- Internet connection (data is fetched live from public APIs).

AlphaGenome Atlas scores are **optional**. GenoMiner works without the `alphagenome` package; you will simply see a note in the report that those scores are unavailable.

## Install

### Recommended (creates the `genominer` and `genominer-gui` commands)

```bash
git clone https://github.com/mmklemm/GenoMiner.git
cd GenoMiner
python3 -m venv .venv
source .venv/bin/activate          # Mac/Linux
# Windows: .venv\Scripts\activate
pip install --upgrade pip
pip install .
```

### Without installing the command names

```bash
pip install -r requirements.txt
python genominer_gui.py
```

### AlphaGenome (optional)

Request a free non-commercial API key at https://alphagenome.google/api  
Paste it into the AlphaGenome box in the GUI (or set the `ALPHAGENOME_API_KEY` environment variable).  
The key is saved only in `~/.genominer/config.json` on that computer and is never stored in this repository.

If `pip install alphagenome` fails:

- Prefer Python 3.12 or 3.13 (see above).
- On Python 3.10 you can try: `pip install "alphagenome==0.10.0"`.
- On macOS, if you see “Failed building wheel for h5py”, switch to Python 3.12/3.13 rather than forcing a source build.

## Run

```bash
genominer-gui
# or
python genominer_gui.py
```

Command-line example:

```bash
genominer --mode protein --gene BRAF --protein V600E
```

Example inputs in the GUI:

- `rs121913529`
- `BRAF V600E` or `BRAF:p.Val600Glu`
- `NM_004333.6:c.1799T>A`

The first query often takes 15–40 seconds while it contacts the databases.  
Use **Open in Browser** for a nicer view of the report.

## macOS notes

### Homebrew not found after install

On Apple Silicon, Homebrew installs to `/opt/homebrew` and may not be on your PATH yet:

```bash
echo 'eval "$(/opt/homebrew/bin/brew shellenv)"' >> ~/.zprofile
eval "$(/opt/homebrew/bin/brew shellenv)"
brew --version
```

Then install a good Python **with Tk support**:

```bash
brew install python@3.12
brew install python-tk@3.12
```

### ModuleNotFoundError: No module named '_tkinter' (Homebrew Python)

Homebrew’s Python does not include Tk by default. After installing Python, run:

```bash
brew install python-tk@3.12
```

Then try launching the GUI again. If the `python-tk@3.12` formula is unavailable, try `brew install python-tk` or `brew reinstall python@3.12`.

**Alternative:** Use the official Python installer from python.org (it includes Tk). Download the Python 3.12 macOS installer from https://www.python.org/downloads/, install it, then create a new virtual environment with that Python.

### Installing Python without Homebrew

Download the Python 3.12 macOS installer from https://www.python.org/downloads/ and run it.  
Then use `python3.12` to create your virtual environment as shown above.

## Troubleshooting

| Problem | Fix |
|---------|-----|
| `brew: command not found` after installing Homebrew | Run the PATH commands in the macOS notes section, then open a new Terminal. |
| `Failed building wheel for h5py` | You are almost certainly on Python 3.15 (or another very new version). Switch to Python 3.12 or 3.13. |
| `alphagenome` fails to install | Use Python 3.11–3.13. On 3.10 try `pip install "alphagenome==0.10.0"`. AlphaGenome is optional — the rest of GenoMiner works without it. |
| `genominer-gui: command not found` | Activate your virtual environment, or run `python genominer_gui.py` from the project folder. |
| `ModuleNotFoundError: No module named '_tkinter'` (macOS + Homebrew) | Run `brew install python-tk@3.12` (or `brew install python-tk`). See the macOS notes section. |
| `ModuleNotFoundError: No module named '_tkinter'` (Linux) | Install the system package: `sudo apt install python3-tk` (Ubuntu/Debian) or equivalent. |
| Window flashes and closes (Windows) | Open Command Prompt, `cd` to the folder, and run `python genominer_gui.py` so you can see the full error. |

## Optional keys

- **AlphaGenome**: https://alphagenome.google/api (for Atlas scores)
- **OMIM**: https://omim.org/api (academic key for additional cross-references)

Both are entered in the GUI and stored only locally.
