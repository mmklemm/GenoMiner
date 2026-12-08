#!/usr/bin/env python3
"""Desktop GUI for GenoMiner. Run: python genominer_gui.py"""

import os
import sys
import tempfile
import threading
import tkinter as tk
import webbrowser
from tkinter import filedialog, messagebox, scrolledtext, ttk

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from genominer import build_html_report, build_report, load_config, save_config


class GenoMinerApp:
    def __init__(self, root):
        self.root = root
        self.root.title("GenoMiner")
        self.root.geometry("980x760")
        self.current_report = ""
        cfg = load_config()

        input_frame = ttk.LabelFrame(root, text="Variant", padding="10")
        input_frame.pack(fill=tk.X, padx=10, pady=(10, 0))

        ttk.Label(input_frame, text="Input type").grid(row=0, column=0, sticky=tk.W)
        self.mode = ttk.Combobox(
            input_frame,
            state="readonly",
            width=28,
            values=("rsID", "HGVS / nucleotide", "Gene + protein change", "Gene only"),
        )
        self.mode.grid(row=0, column=1, sticky=tk.W, padx=6)
        self.mode.current(2)
        self.mode.bind("<<ComboboxSelected>>", lambda _e: self._apply_mode())

        self.query_label = ttk.Label(input_frame, text="Query")
        self.query_label.grid(row=1, column=0, sticky=tk.W, pady=(8, 0))
        self.query_entry = ttk.Entry(input_frame, width=62)
        self.query_entry.grid(row=1, column=1, columnspan=3, sticky=tk.W, padx=6, pady=(8, 0))

        self.gene_label = ttk.Label(input_frame, text="Gene")
        self.gene_label.grid(row=2, column=0, sticky=tk.W, pady=(8, 0))
        self.gene_entry = ttk.Entry(input_frame, width=18)
        self.gene_entry.grid(row=2, column=1, sticky=tk.W, padx=6, pady=(8, 0))
        self.gene_entry.insert(0, "BRAF")
        self.protein_label = ttk.Label(input_frame, text="Protein change")
        self.protein_label.grid(row=2, column=2, sticky=tk.W, pady=(8, 0))
        self.protein_entry = ttk.Entry(input_frame, width=18)
        self.protein_entry.grid(row=2, column=3, sticky=tk.W, padx=6, pady=(8, 0))
        self.protein_entry.insert(0, "V600E")

        ttk.Label(input_frame, text="Second gene (STRING)").grid(row=3, column=0, sticky=tk.W, pady=(8, 0))
        self.partner_entry = ttk.Entry(input_frame, width=18)
        self.partner_entry.grid(row=3, column=1, sticky=tk.W, padx=6, pady=(8, 0))
        self.hint = ttk.Label(input_frame, text="", foreground="#555")
        self.hint.grid(row=4, column=0, columnspan=4, sticky=tk.W, pady=(6, 0))

        buttons = ttk.Frame(root, padding=(10, 8, 10, 0))
        buttons.pack(fill=tk.X)
        self.run_btn = ttk.Button(buttons, text="Annotate", command=self.run_annotation)
        self.run_btn.pack(side=tk.LEFT)
        self.save_btn = ttk.Button(buttons, text="Save Markdown", command=self.save_report, state=tk.DISABLED)
        self.save_btn.pack(side=tk.LEFT, padx=6)
        self.html_btn = ttk.Button(buttons, text="Open in Browser", command=self.open_html, state=tk.DISABLED)
        self.html_btn.pack(side=tk.LEFT)

        keys = ttk.LabelFrame(root, text="AlphaGenome API key", padding="8")
        keys.pack(fill=tk.X, padx=10, pady=(8, 0))
        ttk.Label(keys, text="Your key").grid(row=0, column=0, sticky=tk.W)
        self.ag_entry = ttk.Entry(keys, width=56, show="*")
        self.ag_entry.grid(row=0, column=1, sticky=tk.W, padx=6)
        if cfg.get("alphagenome_api_key"):
            self.ag_entry.insert(0, cfg["alphagenome_api_key"])
        self.ag_show = tk.BooleanVar(value=False)
        ttk.Checkbutton(keys, text="Show", variable=self.ag_show, command=self._toggle_ag_key).grid(row=0, column=2, sticky=tk.W)
        ttk.Button(keys, text="Save key", command=self.save_keys).grid(row=0, column=3, padx=6)
        self.ag_status = ttk.Label(keys, text=self._alphagenome_status(), foreground="#555")
        self.ag_status.grid(row=1, column=0, columnspan=4, sticky=tk.W, pady=(4, 0))

        omim = ttk.LabelFrame(root, text="OMIM API key (optional)", padding="8")
        omim.pack(fill=tk.X, padx=10, pady=(8, 0))
        ttk.Label(omim, text="Your key").grid(row=0, column=0, sticky=tk.W)
        self.omim_entry = ttk.Entry(omim, width=42, show="*")
        self.omim_entry.grid(row=0, column=1, sticky=tk.W, padx=6)
        if cfg.get("omim_api_key"):
            self.omim_entry.insert(0, cfg["omim_api_key"])
        ttk.Label(omim, text="Free academic key: omim.org/api. Saved only on this computer.", foreground="#555").grid(
            row=1, column=0, columnspan=2, sticky=tk.W, pady=(4, 0)
        )

        self.status = ttk.Label(root, text="Ready", relief=tk.SUNKEN, anchor=tk.W)
        self.status.pack(fill=tk.X, side=tk.BOTTOM)
        self.output = scrolledtext.ScrolledText(root, wrap=tk.WORD, font=("Consolas", 10))
        self.output.pack(fill=tk.BOTH, expand=True, padx=10, pady=8)
        self._apply_mode()

    def _alphagenome_status(self) -> str:
        try:
            import alphagenome  # noqa: F401
            installed = "AlphaGenome package is installed."
        except Exception:
            installed = "AlphaGenome package is not installed. Reinstall GenoMiner with pip so the dependency is included."
        return installed + "  Each user pastes their own key from alphagenome.google/api. It is saved only on this computer."

    def _toggle_ag_key(self):
        self.ag_entry.config(show="" if self.ag_show.get() else "*")

    def _mode_key(self) -> str:
        return {
            "rsID": "rsid",
            "HGVS / nucleotide": "hgvs",
            "Gene + protein change": "protein",
            "Gene only": "gene",
        }[self.mode.get()]

    def _apply_mode(self):
        mode = self._mode_key()
        if mode == "rsid":
            self._set_query(True, "rsID", "rs121913529")
            self._set_gene(False, False)
            self.hint.config(text="Uses the Ensembl rsID endpoint only.")
        elif mode == "hgvs":
            self._set_query(True, "HGVS or genomic", "NM_004333.6:c.1799T>A")
            self._set_gene(False, False)
            self.hint.config(text="Examples: NM_004333.6:c.1799T>A, BRAF:c.1799T>A, chr7:140753336:A>T. Not sent to the rsID endpoint.")
        elif mode == "protein":
            self._set_query(False, "Query", "")
            self._set_gene(True, True)
            self.hint.config(text="One-letter (V600E) or three-letter (Val600Glu). Sent as GENE:p.Change to the HGVS endpoint.")
        else:
            self._set_query(False, "Query", "")
            self._set_gene(True, False)
            self.hint.config(text="Gene-level sections only (no variant consequence, frequency, or AlphaGenome score).")

    def _set_query(self, enabled: bool, label: str, placeholder: str):
        self.query_label.config(text=label)
        state = tk.NORMAL if enabled else tk.DISABLED
        self.query_entry.config(state=state)
        if enabled and not self.query_entry.get().strip():
            self.query_entry.insert(0, placeholder)

    def _set_gene(self, gene_on: bool, protein_on: bool):
        self.gene_entry.config(state=tk.NORMAL if gene_on else tk.DISABLED)
        self.protein_entry.config(state=tk.NORMAL if protein_on else tk.DISABLED)

    def save_keys(self):
        cfg = load_config()
        cfg["omim_api_key"] = self.omim_entry.get().strip()
        cfg["alphagenome_api_key"] = self.ag_entry.get().strip()
        save_config(cfg)
        self.status.config(text="AlphaGenome key saved on this computer only (not in the program files).")

    def run_annotation(self):
        mode = self._mode_key()
        text = self.query_entry.get()
        gene = self.gene_entry.get()
        protein = self.protein_entry.get()
        partner = self.partner_entry.get()
        omim_key = self.omim_entry.get()
        ag_key = self.ag_entry.get()
        try:
            from genominer import make_query
            make_query(mode, text, gene, protein, partner)
        except ValueError as e:
            messagebox.showwarning("Input needed", str(e))
            return

        self.save_keys()
        self.run_btn.config(state=tk.DISABLED)
        self.save_btn.config(state=tk.DISABLED)
        self.html_btn.config(state=tk.DISABLED)
        self.output.delete(1.0, tk.END)
        self.output.insert(tk.END, "Working. The window stays responsive; status at the bottom shows the current source.\n")
        self.status.config(text="Starting…")

        def progress(msg):
            self.root.after(0, lambda message=msg: self.status.config(text=message))

        def worker():
            try:
                report = build_report(
                    text,
                    mode=mode,
                    gene=gene,
                    protein=protein,
                    partner=partner,
                    omim_key=omim_key,
                    alphagenome_key=ag_key,
                    progress=progress,
                )
                self.root.after(0, lambda: self.display_report(report))
            except Exception as e:
                self.root.after(0, lambda err=str(e): self.show_error(err))

        threading.Thread(target=worker, daemon=True).start()

    def display_report(self, report):
        self.current_report = report
        self.output.delete(1.0, tk.END)
        self.output.insert(tk.END, report)
        self.status.config(text="Done")
        self.run_btn.config(state=tk.NORMAL)
        self.save_btn.config(state=tk.NORMAL)
        self.html_btn.config(state=tk.NORMAL)

    def show_error(self, msg):
        self.output.delete(1.0, tk.END)
        self.output.insert(tk.END, f"Error: {msg}")
        self.status.config(text="Error")
        self.run_btn.config(state=tk.NORMAL)

    def open_html(self):
        if not self.current_report:
            return
        label = self.query_entry.get().strip() or self.gene_entry.get().strip() or "variant"
        html = build_html_report(self.current_report, label)
        with tempfile.NamedTemporaryFile(mode="w", suffix=".html", delete=False, encoding="utf-8") as f:
            f.write(html)
            path = f.name
        webbrowser.open(f"file://{path}")
        self.status.config(text="Opened styled report in browser")

    def save_report(self):
        if not self.current_report:
            return
        path = filedialog.asksaveasfilename(
            defaultextension=".md",
            filetypes=[("Markdown", "*.md"), ("Text", "*.txt"), ("All files", "*.*")],
            title="Save variant report",
        )
        if path:
            with open(path, "w", encoding="utf-8") as f:
                f.write(self.current_report)
            self.status.config(text=f"Saved to {path}")


def main():
    root = tk.Tk()
    GenoMinerApp(root)
    root.mainloop()


if __name__ == "__main__":
    main()
