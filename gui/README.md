# Eukgene Studio

The Windows app: a Tauri window around the workflow. It writes a config, starts
Snakemake and shows what Snakemake reports. It has no analysis logic of its own.

| Path | What |
|---|---|
| `ui/` | the window, plain HTML and JavaScript; all text is in `ui/text.js` |
| `src-tauri/src/` | `genome.rs` checks the FASTA, `run.rs` writes the config and reads the results, `process.rs` starts and stops programs |
| `prepare_bundle.py` | collects the workflow and the `.exe` tools for the installer |
| `test/use.mjs` | uses the installed app on Windows, from setup to the genome browser |

The installer needs no administrator rights. At the first start the app runs
`windows/setup.ps1`, which downloads Python, TensorFlow and Tiberius into
`%LOCALAPPDATA%\eukgene`.

An analysis is one folder: the results, `run.log`, `eukgene.json` with the
settings, and `work/` with the intermediate files.

To build on Windows: put the tools of `windows/native` in a folder, then

    python gui/prepare_bundle.py TOOLS
    cd gui && npm ci && npm run build

`Eukgene Studio` is a working name; it is set in `tauri.conf.json`, `ui/index.html` and `ui/text.js`.
