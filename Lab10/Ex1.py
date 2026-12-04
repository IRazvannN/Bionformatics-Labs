import math
import random
import tkinter as tk
from tkinter import filedialog, messagebox, ttk
from tkinter.scrolledtext import ScrolledText


DEFAULT_GENOME_NAME = "Test_Sequence_S"
DEFAULT_GENOME = "ATCGATCGATCGATCGTTTTAAAACCCCGGGGATCGCGATATCGCGCGAT"
DEFAULT_OBS_SEQ = (
    "CGCGACGCGTACGTAGCGATCGCGCGATCGCCGTAGCGATCG"
)
DEFAULT_EXP_SEQ = (
    "ATATTTAAATAGATATGATACTTAAATATGATATTTAAAGAT"
)
DEFAULT_WINDOW = "11"
DEFAULT_PSEUDOCOUNT = "1e-6"
DEFAULT_THRESHOLD = "0"

STYLE_BARS = "Signal Bars (0..Max)"
STYLE_LINE = "Full Score Line (with negatives)"

BASES = ("A", "C", "G", "T")
VALID_DNA = set("ACGTN")
LOGO_COLORS = {
    "A": "#16a34a",
    "C": "#2563eb",
    "G": "#d97706",
    "T": "#dc2626",
}


def parse_model_sequences(raw_text, label="Model"):
    text = raw_text.strip()
    if not text:
        raise ValueError(f"Enter a DNA sequence for {label}.")

    sequences = []
    parts = []
    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if parts:
                sequences.append("".join(parts).upper())
                parts = []
        else:
            parts.append("".join(line.split()).upper())
    if parts:
        sequences.append("".join(parts).upper())

    if not sequences:
        raise ValueError(f"No valid DNA sequence found for {label}.")

    has_transition = False
    for seq in sequences:
        invalid = sorted(set(seq) - VALID_DNA)
        if invalid:
            raise ValueError(
                f"{label} contains invalid characters ({', '.join(invalid)}). "
                "Use only A, C, G, T, N."
            )
        if len(seq) >= 2:
            has_transition = True

    if not has_transition:
        raise ValueError(f"{label} needs at least 2 DNA bases to compute transitions.")

    return sequences


def parse_fasta_text(raw_text):
    text = raw_text.strip()
    if not text:
        raise ValueError("Enter a DNA sequence or load a FASTA file.")

    records = []
    name = None
    parts = []

    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None or parts:
                records.append((name or f"Sequence {len(records) + 1}", "".join(parts).upper()))
            name = line[1:].strip() or f"Sequence {len(records) + 1}"
            parts = []
        else:
            parts.append("".join(line.split()).upper())

    if name is not None or parts:
        records.append((name or f"Sequence {len(records) + 1}", "".join(parts).upper()))

    cleaned = []
    for rec_name, seq in records:
        if not seq:
            continue
        invalid = sorted(set(seq) - VALID_DNA)
        if invalid:
            raise ValueError(
                f"Sequence '{rec_name}' contains invalid characters ({', '.join(invalid)}). "
                "Use only A, C, G, T, N."
            )
        cleaned.append((rec_name, seq))

    if not cleaned:
        raise ValueError("No valid DNA sequence found.")
    return cleaned


def build_transition_matrix(sequences, pseudocount=1e-6):
    if pseudocount <= 0:
        raise ValueError("Pseudocount must be positive (> 0).")

    pair_counts = {f_base: {t_base: 0 for t_base in BASES} for f_base in BASES}
    from_counts = {f_base: 0 for f_base in BASES}

    for seq in sequences:
        for idx in range(len(seq) - 1):
            f_base = seq[idx]
            t_base = seq[idx + 1]
            if f_base in pair_counts and t_base in pair_counts[f_base]:
                pair_counts[f_base][t_base] += 1
                from_counts[f_base] += 1

    probs = {f_base: {} for f_base in BASES}
    for f_base in BASES:
        nf = from_counts[f_base]
        if nf == 0:
            for t_base in BASES:
                probs[f_base][t_base] = 0.25
        else:
            for t_base in BASES:
                raw_cnt = pair_counts[f_base][t_base]
                adj_cnt = float(pseudocount) if raw_cnt == 0 else float(raw_cnt)
                probs[f_base][t_base] = adj_cnt / nf

    return pair_counts, from_counts, probs


def build_log_likelihood_matrix(probs_obs, probs_exp):
    return {
        f_base: {
            t_base: math.log2(probs_obs[f_base][t_base] / probs_exp[f_base][t_base])
            for t_base in BASES
        }
        for f_base in BASES
    }


def compute_letter_frequencies(sequence):
    counts = {base: 0 for base in BASES}
    for ch in sequence.upper():
        if ch in counts:
            counts[ch] += 1
    total_valid = sum(counts.values())
    if total_valid > 0:
        freqs = {base: counts[base] / total_valid for base in BASES}
    else:
        freqs = {base: 0.0 for base in BASES}
    return counts, freqs, total_valid


def scan_genome_markov(genome, llm, width):
    if width < 2:
        raise ValueError("Window length (W) must be at least 2 bases.")
    if len(genome) < width:
        raise ValueError(
            f"Genome length ({len(genome)} bp) is shorter than scanning window ({width} bp)."
        )

    n_windows = len(genome) - width + 1
    scores = []
    for start in range(n_windows):
        total = 0.0
        for j in range(width - 1):
            f_base = genome[start + j]
            t_base = genome[start + j + 1]
            row = llm.get(f_base)
            if row is not None and t_base in row:
                total += row[t_base]
        scores.append(total)
    return scores


class FastaRecordDialog(tk.Toplevel):
    def __init__(self, parent, records, title="Select FASTA Record"):
        super().__init__(parent)
        self.title(title)
        self.geometry("620x380")
        self.minsize(460, 300)
        self.transient(parent)
        self.grab_set()

        self.records = records
        self.selected_record = None

        ttk.Label(
            self,
            text=f"Select one FASTA sequence to scan ({len(records)} found):",
            padding=(10, 10, 10, 6),
        ).pack(anchor="w")

        frame = ttk.Frame(self, padding=(10, 0, 10, 8))
        frame.pack(fill="both", expand=True)

        scroll = ttk.Scrollbar(frame, orient="vertical")
        scroll.pack(side="right", fill="y")

        self.listbox = tk.Listbox(
            frame, font=("Consolas", 10), yscrollcommand=scroll.set
        )
        self.listbox.pack(side="left", fill="both", expand=True)
        scroll.config(command=self.listbox.yview)

        for idx, (name, seq) in enumerate(records, start=1):
            self.listbox.insert(tk.END, f"{idx}. {name} ({len(seq):,} bp)")
        if records:
            self.listbox.selection_set(0)

        self.listbox.bind("<Double-Button-1>", lambda _e: self._confirm())
        self.listbox.bind("<Return>", lambda _e: self._confirm())

        btns = ttk.Frame(self, padding=(10, 0, 10, 10))
        btns.pack(fill="x")
        ttk.Button(btns, text="Load Sequence", command=self._confirm).pack(side="left")
        ttk.Button(btns, text="Cancel", command=self.destroy).pack(side="right")

    def _confirm(self):
        sel = self.listbox.curselection()
        if not sel:
            return
        self.selected_record = self.records[sel[0]]
        self.destroy()


class MotifScannerApp:
    def __init__(self, root):
        self.root = root
        self.root.title("Markov Transition LLM DNA Genome Scanner")
        self.root.geometry("1360x860")
        self.root.minsize(1040, 700)

        self.genome_name = DEFAULT_GENOME_NAME
        self.genome = DEFAULT_GENOME
        self.obs_seqs = []
        self.exp_seqs = []
        self.obs_pair_counts = {}
        self.obs_from_counts = {}
        self.obs_probs = {}
        self.exp_pair_counts = {}
        self.exp_from_counts = {}
        self.exp_probs = {}
        self.llm = {}
        self.bg_counts = {b: 0 for b in BASES}
        self.bg_freqs = {b: 0.0 for b in BASES}
        self.bg_total = 0
        self.scores = []
        self.width = int(DEFAULT_WINDOW)
        self.threshold = 0.0
        self.has_scanned = False
        self.tooltip_window = None
        self.zoom_px = 18.0
        self.selected_win = None
        self.hover_win = None
        self._updating_zoom = False
        self._hit_positions = {}
        self._matrix_cells = []

        self._build_ui()
        self._show_ready_state()

    def _build_ui(self):
        top = ttk.Frame(self.root, padding=(10, 8, 10, 6))
        top.pack(fill="x")

        setup_frame = ttk.Frame(top)
        setup_frame.pack(fill="x")
        setup_frame.columnconfigure(0, weight=3)
        setup_frame.columnconfigure(1, weight=2)
        setup_frame.columnconfigure(2, weight=2)

        genome_box = ttk.LabelFrame(
            setup_frame, text="Target Genome / FASTA Sequence", padding=8
        )
        genome_box.grid(row=0, column=0, sticky="nsew", padx=(0, 6))

        g_top = ttk.Frame(genome_box)
        g_top.pack(fill="x")
        ttk.Button(g_top, text="Load FASTA", command=self.load_fasta_file).pack(
            side="left", padx=(0, 8)
        )
        self.genome_info_label = ttk.Label(
            g_top,
            text=f"{DEFAULT_GENOME_NAME} ({len(DEFAULT_GENOME):,} bp)",
            font=("Arial", 9, "bold"),
        )
        self.genome_info_label.pack(side="left")

        g_scroll = ttk.Scrollbar(genome_box, orient="vertical")
        g_scroll.pack(side="right", fill="y", pady=(6, 0))
        self.genome_text = tk.Text(
            genome_box,
            height=4,
            font=("Consolas", 10),
            wrap="word",
            yscrollcommand=g_scroll.set,
        )
        self.genome_text.pack(fill="both", expand=True, pady=(6, 0))
        g_scroll.config(command=self.genome_text.yview)
        self.genome_text.insert("1.0", DEFAULT_GENOME)

        obs_box = ttk.LabelFrame(
            setup_frame, text="Sequence 1: Observed Model (Matrix P)", padding=8
        )
        obs_box.grid(row=0, column=1, sticky="nsew", padx=4)

        obs_top = ttk.Frame(obs_box)
        obs_top.pack(fill="x")
        ttk.Button(
            obs_top,
            text="Load FASTA",
            command=lambda: self.load_model_fasta("obs"),
        ).pack(side="left", padx=(0, 6))
        ttk.Button(
            obs_top, text="Randomize", command=self.randomize_models
        ).pack(side="left")

        obs_scroll = ttk.Scrollbar(obs_box, orient="vertical")
        obs_scroll.pack(side="right", fill="y", pady=(6, 0))
        self.obs_text = tk.Text(
            obs_box,
            height=4,
            font=("Consolas", 10),
            wrap="word",
            yscrollcommand=obs_scroll.set,
        )
        self.obs_text.pack(fill="both", expand=True, pady=(6, 0))
        obs_scroll.config(command=self.obs_text.yview)
        self.obs_text.insert("1.0", DEFAULT_OBS_SEQ)

        exp_box = ttk.LabelFrame(
            setup_frame, text="Sequence 2: Expected Model (Matrix B)", padding=8
        )
        exp_box.grid(row=0, column=2, sticky="nsew", padx=(6, 0))

        exp_top = ttk.Frame(exp_box)
        exp_top.pack(fill="x")
        ttk.Button(
            exp_top,
            text="Load FASTA",
            command=lambda: self.load_model_fasta("exp"),
        ).pack(side="left", padx=(0, 6))
        ttk.Button(
            exp_top, text="Reset Defaults", command=self.reset_defaults
        ).pack(side="left")

        exp_scroll = ttk.Scrollbar(exp_box, orient="vertical")
        exp_scroll.pack(side="right", fill="y", pady=(6, 0))
        self.exp_text = tk.Text(
            exp_box,
            height=4,
            font=("Consolas", 10),
            wrap="word",
            yscrollcommand=exp_scroll.set,
        )
        self.exp_text.pack(fill="both", expand=True, pady=(6, 0))
        exp_scroll.config(command=self.exp_text.yview)
        self.exp_text.insert("1.0", DEFAULT_EXP_SEQ)

        ctrl_bar = ttk.Frame(top, padding=(0, 8, 0, 0))
        ctrl_bar.pack(fill="x")

        ttk.Label(ctrl_bar, text="Window (W):").pack(side="left")
        self.win_var = tk.StringVar(value=DEFAULT_WINDOW)
        win_entry = ttk.Entry(ctrl_bar, textvariable=self.win_var, width=5)
        win_entry.pack(side="left", padx=(4, 10))
        win_entry.bind("<Return>", lambda _e: self.run_scan())

        ttk.Label(ctrl_bar, text="Pseudocount:").pack(side="left")
        self.pseudo_var = tk.StringVar(value=DEFAULT_PSEUDOCOUNT)
        ttk.Entry(ctrl_bar, textvariable=self.pseudo_var, width=8).pack(
            side="left", padx=(4, 10)
        )

        ttk.Label(ctrl_bar, text="Threshold:").pack(side="left")
        self.thresh_var = tk.StringVar(value=DEFAULT_THRESHOLD)
        thresh_entry = ttk.Entry(ctrl_bar, textvariable=self.thresh_var, width=6)
        thresh_entry.pack(side="left", padx=(4, 10))
        thresh_entry.bind("<Return>", lambda _e: self.run_scan())

        ttk.Label(ctrl_bar, text="Chart Style:").pack(side="left")
        self.style_var = tk.StringVar(value=STYLE_BARS)
        style_combo = ttk.Combobox(
            ctrl_bar,
            textvariable=self.style_var,
            values=(STYLE_BARS, STYLE_LINE),
            state="readonly",
            width=26,
        )
        style_combo.pack(side="left", padx=(4, 12))
        style_combo.bind("<<ComboboxSelected>>", lambda _e: self.draw_chart())

        ttk.Button(ctrl_bar, text="Scan Genome", command=self.run_scan).pack(
            side="left", padx=(0, 12)
        )

        ttk.Label(ctrl_bar, text="Zoom:").pack(side="left")
        ttk.Button(ctrl_bar, text="Fit", width=5, command=self.zoom_fit).pack(
            side="left", padx=(4, 4)
        )
        self.zoom_var = tk.DoubleVar(value=18.0)
        self.zoom_scale = ttk.Scale(
            ctrl_bar,
            from_=0.5,
            to=34.0,
            orient="horizontal",
            variable=self.zoom_var,
            length=130,
            command=self._on_zoom_slider,
        )
        self.zoom_scale.pack(side="left", padx=(0, 6))
        self.zoom_label = ttk.Label(ctrl_bar, text="", width=11)
        self.zoom_label.pack(side="left")

        self.status_label = ttk.Label(
            ctrl_bar, text="Not scanned yet", font=("Arial", 9, "bold")
        )
        self.status_label.pack(side="right")

        main_paned = ttk.PanedWindow(self.root, orient="vertical")
        main_paned.pack(fill="both", expand=True, padx=10, pady=(0, 10))

        chart_box = ttk.LabelFrame(
            main_paned,
            text="Markov LLM Scan Signal Chart & DNA Sequence Track",
            padding=4,
        )
        canvas_grid = ttk.Frame(chart_box)
        canvas_grid.pack(fill="both", expand=True)

        self.canvas = tk.Canvas(
            canvas_grid, background="#ffffff", highlightthickness=0
        )
        self.h_scroll = ttk.Scrollbar(
            canvas_grid, orient="horizontal", command=self.canvas.xview
        )
        self.canvas.configure(xscrollcommand=self.h_scroll.set)

        self.canvas.grid(row=0, column=0, sticky="nsew")
        self.h_scroll.grid(row=1, column=0, sticky="ew")
        canvas_grid.rowconfigure(0, weight=1)
        canvas_grid.columnconfigure(0, weight=1)

        self.canvas.bind("<Configure>", lambda _e: self.draw_chart())
        self.canvas.bind("<Motion>", self._on_canvas_motion)
        self.canvas.bind("<Button-1>", self._on_canvas_click)
        self.canvas.bind("<Leave>", self._on_canvas_leave)
        self.canvas.bind("<MouseWheel>", self._on_canvas_wheel)

        main_paned.add(chart_box, weight=3)

        bottom_paned = ttk.PanedWindow(main_paned, orient="horizontal")

        logo_box = ttk.LabelFrame(
            bottom_paned,
            text="Matrix P (Observed Tr), Matrix B (Expected Tr) & LLM = log2(P / B)",
            padding=4,
        )
        self.matrix_canvas = tk.Canvas(
            logo_box, background="#ffffff", highlightthickness=0
        )
        self.matrix_canvas.pack(fill="both", expand=True)
        self.matrix_canvas.bind("<Configure>", lambda _e: self.draw_matrix_heatmaps())
        self.matrix_canvas.bind("<Motion>", self._on_matrix_motion)
        self.matrix_canvas.bind("<Leave>", lambda _e: self._hide_tooltip())
        bottom_paned.add(logo_box, weight=5)

        notebook = ttk.Notebook(bottom_paned)
        tab_hits = ttk.Frame(notebook)
        tab_matrices = ttk.Frame(notebook)
        tab_windows = ttk.Frame(notebook)

        notebook.add(tab_hits, text="Signal Hits & Letter Freqs")
        notebook.add(tab_matrices, text="Counts, Tr & LLM Matrices")
        notebook.add(tab_windows, text="All Window Scores")

        self.hits_text = ScrolledText(
            tab_hits, height=10, wrap="word", state="disabled", font=("Consolas", 10)
        )
        self.hits_text.pack(fill="both", expand=True, padx=4, pady=4)
        self.hits_text.bind("<Button-1>", self._on_hits_click)

        self.matrices_text = ScrolledText(
            tab_matrices, height=10, wrap="none", state="disabled", font=("Consolas", 10)
        )
        self.matrices_text.pack(fill="both", expand=True, padx=4, pady=4)

        self.windows_text = ScrolledText(
            tab_windows, height=10, wrap="none", state="disabled", font=("Consolas", 10)
        )
        self.windows_text.pack(fill="both", expand=True, padx=4, pady=4)

        bottom_paned.add(notebook, weight=6)
        main_paned.add(bottom_paned, weight=2)

    def _set_text(self, widget, text):
        widget.config(state="normal")
        widget.delete("1.0", tk.END)
        widget.insert("1.0", text)
        widget.config(state="disabled")

    def _show_ready_state(self):
        self.has_scanned = False
        self.scores = []
        self.bg_counts = {b: 0 for b in BASES}
        self.bg_freqs = {b: 0.0 for b in BASES}
        self.bg_total = 0
        self.selected_win = None
        self.hover_win = None
        self._matrix_cells = []
        self.status_label.config(text="Not scanned yet", foreground="#475569")
        self.zoom_label.config(text="")
        self.draw_chart()
        self.draw_matrix_heatmaps()
        ready_msg = (
            "READY TO SCAN\n"
            "------------------------------------------------------------------------\n"
            "1. Load a target FASTA genome (or use the preloaded sequence S).\n"
            "2. Provide Sequence 1 (Observed -> Matrix P) and Sequence 2 (Expected -> Matrix B).\n"
            "3. Set Window (W) and click 'Scan Genome' to compute Tr = Dft/Nf,\n"
            "   LLM = log2(P / B), and scan the genome."
        )
        self._set_text(self.hits_text, ready_msg)
        self._set_text(self.matrices_text, "Transition and LLM matrices will appear after clicking 'Scan Genome'.")
        self._set_text(self.windows_text, "Window scores will appear after clicking 'Scan Genome'.")

    def reset_defaults(self):
        self.genome_name = DEFAULT_GENOME_NAME
        self._loaded_full_seq = None
        self._loaded_obs_full = None
        self._loaded_exp_full = None
        self.genome_text.delete("1.0", tk.END)
        self.genome_text.insert("1.0", DEFAULT_GENOME)
        self.genome_info_label.config(
            text=f"{DEFAULT_GENOME_NAME} ({len(DEFAULT_GENOME):,} bp)"
        )
        self.obs_text.delete("1.0", tk.END)
        self.obs_text.insert("1.0", DEFAULT_OBS_SEQ)
        self.exp_text.delete("1.0", tk.END)
        self.exp_text.insert("1.0", DEFAULT_EXP_SEQ)
        self.win_var.set(DEFAULT_WINDOW)
        self.pseudo_var.set(DEFAULT_PSEUDOCOUNT)
        self.thresh_var.set(DEFAULT_THRESHOLD)
        if self.has_scanned:
            self.run_scan()
        else:
            self._show_ready_state()

    def randomize_models(self):
        self._loaded_obs_full = None
        self._loaded_exp_full = None
        obs_seq = "".join(random.choice("CCGGATCG") for _ in range(60))
        exp_seq = "".join(random.choice("AATTAATC") for _ in range(60))
        self.obs_text.delete("1.0", tk.END)
        self.obs_text.insert("1.0", obs_seq)
        self.exp_text.delete("1.0", tk.END)
        self.exp_text.insert("1.0", exp_seq)
        self.status_label.config(
            text="Random models ready — click 'Scan Genome'", foreground="#0f172a"
        )

    def load_model_fasta(self, target_model):
        path = filedialog.askopenfilename(
            title="Open Model FASTA File",
            filetypes=[
                ("FASTA / Text", "*.fasta *.fa *.fna *.txt"),
                ("All files", "*.*"),
            ],
        )
        if not path:
            return
        try:
            with open(path, "r", encoding="utf-8", errors="replace") as handle:
                content = handle.read()
            records = parse_fasta_text(content)
        except (OSError, ValueError) as err:
            messagebox.showerror("FASTA Error", str(err), parent=self.root)
            return

        if len(records) == 1:
            chosen = records[0]
        else:
            file_name = path.replace("\\", "/").split("/")[-1]
            dialog = FastaRecordDialog(
                self.root, records, title=f"Select Sequence - {file_name}"
            )
            self.root.wait_window(dialog)
            if not dialog.selected_record:
                return
            chosen = dialog.selected_record

        seq = chosen[1]
        widget = self.obs_text if target_model == "obs" else self.exp_text
        widget.delete("1.0", tk.END)
        if len(seq) > 60000:
            widget.insert("1.0", seq[:60000] + "\n...")
            if target_model == "obs":
                self._loaded_obs_full = seq
            else:
                self._loaded_exp_full = seq
        else:
            if target_model == "obs":
                self._loaded_obs_full = None
            else:
                self._loaded_exp_full = None
            widget.insert("1.0", seq)
        label = "Matrix P (Observed)" if target_model == "obs" else "Matrix B (Expected)"
        self.status_label.config(
            text=f"Loaded {label} ({len(seq):,} bp) — click 'Scan Genome'",
            foreground="#0f172a",
        )

    def load_fasta_file(self):
        path = filedialog.askopenfilename(
            title="Open FASTA File",
            filetypes=[
                ("FASTA / Text", "*.fasta *.fa *.fna *.txt"),
                ("All files", "*.*"),
            ],
        )
        if not path:
            return
        try:
            with open(path, "r", encoding="utf-8", errors="replace") as handle:
                content = handle.read()
            records = parse_fasta_text(content)
        except (OSError, ValueError) as err:
            messagebox.showerror("FASTA Error", str(err), parent=self.root)
            return

        if len(records) == 1:
            chosen = records[0]
        else:
            file_name = path.replace("\\", "/").split("/")[-1]
            dialog = FastaRecordDialog(
                self.root, records, title=f"Select Sequence - {file_name}"
            )
            self.root.wait_window(dialog)
            if not dialog.selected_record:
                return
            chosen = dialog.selected_record

        self.genome_name, seq = chosen
        self.genome_info_label.config(
            text=f"{self.genome_name[:42]} ({len(seq):,} bp)"
        )
        self.genome_text.delete("1.0", tk.END)
        if len(seq) > 60000:
            self.genome_text.insert("1.0", seq[:60000] + "\n...")
            self._loaded_full_seq = seq
        else:
            self._loaded_full_seq = None
            self.genome_text.insert("1.0", seq)
        self.status_label.config(
            text="Target FASTA loaded — click 'Scan Genome'", foreground="#0f172a"
        )

    def _current_model_sequences(self, widget, full_attr, label):
        raw = widget.get("1.0", tk.END).strip()
        full_seq = getattr(self, full_attr, None)
        if full_seq and raw.endswith("..."):
            return [full_seq]
        return parse_model_sequences(raw, label=label)

    def _current_genome_sequence(self):
        raw = self.genome_text.get("1.0", tk.END).strip()
        if getattr(self, "_loaded_full_seq", None) and raw.endswith("..."):
            return self.genome_name, self._loaded_full_seq
        records = parse_fasta_text(raw)
        if len(records) == 1 and not raw.startswith(">"):
            return self.genome_name, records[0][1]
        return records[0]

    def run_scan(self):
        self._hide_tooltip()
        try:
            width = int(self.win_var.get().strip())
            pseudocount = float(self.pseudo_var.get().strip())
            threshold = float(self.thresh_var.get().strip())
            obs_seqs = self._current_model_sequences(
                self.obs_text, "_loaded_obs_full", "Sequence 1 (Observed / Matrix P)"
            )
            exp_seqs = self._current_model_sequences(
                self.exp_text, "_loaded_exp_full", "Sequence 2 (Expected / Matrix B)"
            )
            g_name, genome = self._current_genome_sequence()
            obs_pair_counts, obs_from_counts, obs_probs = build_transition_matrix(
                obs_seqs, pseudocount=pseudocount
            )
            exp_pair_counts, exp_from_counts, exp_probs = build_transition_matrix(
                exp_seqs, pseudocount=pseudocount
            )
            llm = build_log_likelihood_matrix(obs_probs, exp_probs)
            bg_counts, bg_freqs, bg_total = compute_letter_frequencies(genome)
            scores = scan_genome_markov(genome, llm, width)
        except ValueError as err:
            messagebox.showerror("Input Error", str(err), parent=self.root)
            return

        self.genome_name = g_name
        self.genome = genome
        self.obs_seqs = obs_seqs
        self.exp_seqs = exp_seqs
        self.obs_pair_counts = obs_pair_counts
        self.obs_from_counts = obs_from_counts
        self.obs_probs = obs_probs
        self.exp_pair_counts = exp_pair_counts
        self.exp_from_counts = exp_from_counts
        self.exp_probs = exp_probs
        self.llm = llm
        self.bg_counts = bg_counts
        self.bg_freqs = bg_freqs
        self.bg_total = bg_total
        self.width = width
        self.threshold = threshold
        self.scores = scores
        self.has_scanned = True
        self.selected_win = None
        self.hover_win = None

        self.genome_info_label.config(
            text=f"{self.genome_name[:42]} ({len(self.genome):,} bp)"
        )

        fit_val = self._fit_zoom_value()
        if len(self.genome) <= 60:
            self.zoom_px = 26.0
        elif len(self.genome) <= 180:
            self.zoom_px = 14.0
        else:
            self.zoom_px = fit_val

        self._updating_zoom = True
        self.zoom_scale.configure(from_=max(0.05, min(fit_val, 1.0)), to=34.0)
        self.zoom_var.set(self.zoom_px)
        self._updating_zoom = False

        hits_count = sum(1 for sc in scores if sc >= threshold)
        self.status_label.config(
            text=f"W = {width} | {len(scores):,} windows | {hits_count:,} >= {threshold:g}",
            foreground="#0f172a",
        )

        self.draw_chart()
        self.draw_matrix_heatmaps()
        self.render_hits()
        self.render_matrices()
        self.render_windows()

    def _fit_zoom_value(self):
        view_w = max(self.canvas.winfo_width(), 900)
        usable = max(view_w - 110, 200)
        return usable / max(len(self.genome), 1)

    def _on_zoom_slider(self, value):
        if self._updating_zoom or not self.has_scanned:
            return
        self.zoom_px = max(float(value), self._fit_zoom_value())
        self.draw_chart()

    def zoom_fit(self):
        if not self.has_scanned:
            return
        self.zoom_px = self._fit_zoom_value()
        self._updating_zoom = True
        self.zoom_var.set(self.zoom_px)
        self._updating_zoom = False
        self.draw_chart()
        self.canvas.xview_moveto(0)

    def _on_canvas_wheel(self, event):
        if not self.has_scanned:
            return
        if event.state & 0x0004:
            fit_val = self._fit_zoom_value()
            if event.delta > 0:
                self.zoom_px = min(34.0, max(self.zoom_px * 1.4, 0.5))
            else:
                self.zoom_px = max(fit_val, self.zoom_px / 1.4)
            self._updating_zoom = True
            self.zoom_var.set(self.zoom_px)
            self._updating_zoom = False
            self.draw_chart()
        else:
            self.canvas.xview_scroll(-int(event.delta / 120) * 3, "units")

    def jump_to_window(self, win_idx):
        if not self.has_scanned or not (0 <= win_idx < len(self.scores)):
            return
        self.selected_win = win_idx
        if self.zoom_px < 16.0:
            self.zoom_px = 18.0
            self._updating_zoom = True
            self.zoom_var.set(self.zoom_px)
            self._updating_zoom = False
        self.draw_chart()

        geom = getattr(self, "_chart_geom", None)
        if geom:
            view_w = max(self.canvas.winfo_width(), 1)
            total_w = geom["total_w"]
            target_px = geom["left"] + (win_idx + self.width / 2) * geom["px_per_base"]
            frac = max(0.0, min(1.0, (target_px - view_w / 2) / max(total_w, 1)))
            self.canvas.xview_moveto(frac)

    def draw_chart(self):
        canvas = self.canvas
        canvas.delete("all")

        if not self.has_scanned or not self.scores:
            canvas.configure(scrollregion=(0, 0, 0, 0))
            w = max(canvas.winfo_width(), 600)
            h = max(canvas.winfo_height(), 240)
            canvas.create_text(
                w / 2,
                h / 2,
                text="Load a FASTA genome / sequence and click 'Scan Genome' to view signal scores.",
                fill="#475569",
                font=("Arial", 11),
            )
            return

        view_w = max(canvas.winfo_width(), 700)
        h = max(canvas.winfo_height(), 260)
        left = 30
        right_axis = 72
        top = 34
        seq_band = 52
        bottom = h - seq_band - 20

        if bottom <= top + 40:
            return

        n_bases = len(self.genome)
        plot_w = max(view_w - left - right_axis, n_bases * self.zoom_px)
        total_w = left + plot_w + right_axis
        px_per_base = plot_w / max(n_bases, 1)

        canvas.configure(scrollregion=(0, 0, total_w, h))
        self.zoom_label.config(text=f"{px_per_base:.1f} px/bp")

        bar_mode = self.style_var.get() == STYLE_BARS
        if bar_mode:
            y_min = 0.0
            y_max = max(max(self.scores), self.threshold, 1.0) * 1.08
        else:
            y_min = min(min(self.scores), self.threshold, 0.0)
            y_max = max(max(self.scores), self.threshold, 0.0)
            span_tmp = y_max - y_min
            if span_tmp < 1e-9:
                y_min -= 1.0
                y_max += 1.0
            else:
                y_min -= span_tmp * 0.08
                y_max += span_tmp * 0.08

        y_span = y_max - y_min

        def score_to_y(val):
            return bottom - ((val - y_min) / y_span) * (bottom - top)

        def base_to_x(idx):
            return left + (idx + 0.5) * px_per_base

        self._chart_geom = {
            "left": left,
            "top": top,
            "bottom": bottom,
            "total_w": total_w,
            "px_per_base": px_per_base,
        }

        canvas.create_text(
            left + plot_w / 2,
            15,
            text=(
                f"{self.genome_name} ({n_bases:,} bp)  |  W = {self.width}  |  "
                f"{len(self.scores):,} windows"
            ),
            fill="#0f172a",
            font=("Arial", 10, "bold"),
        )

        axis_x = left + plot_w + 6
        canvas.create_line(axis_x, top, axis_x, bottom, fill="#1e293b", width=1)
        for step in range(6):
            frac = step / 5.0
            val = y_min + frac * y_span
            gy = bottom - frac * (bottom - top)
            canvas.create_line(left, gy, left + plot_w, gy, fill="#f1f5f9")
            canvas.create_line(axis_x, gy, axis_x + 5, gy, fill="#1e293b")
            canvas.create_text(
                axis_x + 9,
                gy,
                text=f"{val:.1f}",
                anchor="w",
                fill="#334155",
                font=("Consolas", 8),
            )

        y_zero = score_to_y(0.0)
        if not bar_mode:
            canvas.create_line(left, y_zero, left + plot_w, y_zero, fill="#94a3b8", dash=(4, 4))

        if self.threshold > y_min:
            y_thresh = score_to_y(self.threshold)
            canvas.create_line(
                left, y_thresh, left + plot_w, y_thresh, fill="#d97706", dash=(5, 3), width=1
            )

        canvas.create_line(left, bottom, left + plot_w, bottom, fill="#1e293b", width=1)

        n_scores = len(self.scores)
        if bar_mode:
            bar_w = max(2, min(10, int(px_per_base * 0.55)))
            if n_scores <= 3000:
                for idx, sc in enumerate(self.scores):
                    if sc <= 0.0:
                        continue
                    px = base_to_x(idx)
                    py = score_to_y(sc)
                    col = "#b91c1c" if sc >= self.threshold else "#94a3b8"
                    canvas.create_rectangle(
                        px - bar_w / 2, py, px + bar_w / 2, bottom, fill=col, outline=""
                    )
            else:
                bucket = n_scores / 2500
                for b_idx in range(2500):
                    i0 = int(b_idx * bucket)
                    i1 = max(i0 + 1, int((b_idx + 1) * bucket))
                    best_i = max(range(i0, i1), key=lambda k: self.scores[k])
                    sc = self.scores[best_i]
                    if sc <= 0.0:
                        continue
                    px = base_to_x(best_i)
                    py = score_to_y(sc)
                    col = "#b91c1c" if sc >= self.threshold else "#94a3b8"
                    canvas.create_line(px, bottom, px, py, fill=col, width=2)
        else:
            max_points = 3000
            if n_scores <= max_points:
                pts = []
                for idx, sc in enumerate(self.scores):
                    pts.append(base_to_x(idx))
                    pts.append(score_to_y(sc))
                if len(pts) >= 4:
                    canvas.create_line(*pts, fill="#2563eb", width=2)
            else:
                bucket = n_scores / max_points
                pts = []
                for b_idx in range(max_points):
                    i0 = int(b_idx * bucket)
                    i1 = max(i0 + 1, int((b_idx + 1) * bucket))
                    chunk = self.scores[i0:i1]
                    best_i = i0 + max(range(len(chunk)), key=lambda k: abs(chunk[k]))
                    pts.append(base_to_x(best_i))
                    pts.append(score_to_y(self.scores[best_i]))
                if len(pts) >= 4:
                    canvas.create_line(*pts, fill="#2563eb", width=2)

        active_win = self.hover_win if self.hover_win is not None else self.selected_win
        if active_win is not None and 0 <= active_win < n_scores:
            ax = base_to_x(active_win)
            ay = score_to_y(max(self.scores[active_win], y_min))
            canvas.create_rectangle(
                ax - max(3, px_per_base * 0.35),
                top,
                ax + max(3, px_per_base * 0.35),
                bottom,
                outline="#475569",
                dash=(3, 3),
            )
            if self.scores[active_win] > 0 or not bar_mode:
                canvas.create_oval(
                    ax - 4, ay - 4, ax + 4, ay + 4, fill="#f59e0b", outline="#0f172a"
                )

        seq_y = bottom + 18
        pos_y = bottom + 38
        if px_per_base >= 11.0:
            font_sz = 10 if px_per_base >= 16 else 8
            for idx, base in enumerate(self.genome):
                bx = base_to_x(idx)
                canvas.create_line(bx, bottom, bx, bottom + 4, fill="#475569")
                in_active = (
                    active_win is not None
                    and active_win <= idx < active_win + self.width
                )
                if in_active:
                    canvas.create_rectangle(
                        bx - px_per_base / 2,
                        seq_y - 9,
                        bx + px_per_base / 2,
                        seq_y + 9,
                        fill="#0f172a",
                        outline="",
                    )
                    txt_col = "#ffffff"
                else:
                    txt_col = "#0f172a"
                canvas.create_text(
                    bx,
                    seq_y,
                    text=base,
                    fill=txt_col,
                    font=("Consolas", font_sz, "bold"),
                )
                if n_bases <= 50 or (idx + 1) % 5 == 0 or idx == 0:
                    canvas.create_text(
                        bx,
                        pos_y,
                        text=str(idx + 1),
                        fill="#64748b",
                        font=("Consolas", 8),
                    )
        else:
            tick_step = max(1, int(85 / max(px_per_base, 1e-6)))
            nice_steps = (1, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000)
            chosen_step = next((s for s in nice_steps if s >= tick_step), 20000)
            for pos in range(1, n_bases + 1, chosen_step):
                bx = base_to_x(pos - 1)
                canvas.create_line(bx, bottom, bx, bottom + 5, fill="#475569")
                canvas.create_text(
                    bx,
                    bottom + 14,
                    text=str(pos),
                    fill="#475569",
                    font=("Consolas", 8),
                )
            canvas.create_text(
                left + plot_w / 2,
                pos_y,
                text="Zoom in (or click a signal hit below) to view individual DNA bases",
                fill="#64748b",
                font=("Arial", 9),
            )

    def _format_bg_summary(self):
        if self.bg_total <= 0:
            return "A: 0 (0.0%) | C: 0 (0.0%) | G: 0 (0.0%) | T: 0 (0.0%)"
        parts = [
            f"{b}: {self.bg_counts[b]:,} ({self.bg_freqs[b] * 100:.1f}%)"
            for b in BASES
        ]
        gc_pct = (self.bg_freqs["G"] + self.bg_freqs["C"]) * 100.0
        parts.append(f"GC: {gc_pct:.1f}%")
        return " | ".join(parts)

    def _draw_matrix_grid(self, canvas, x0, y0, size, title, matrix, mode):
        canvas.create_text(
            x0 + size / 2,
            y0 - 24,
            text=title,
            fill="#0f172a",
            font=("Arial", 9, "bold"),
        )
        cell = size / 4.0
        for j, t_base in enumerate(BASES):
            cx = x0 + (j + 0.5) * cell
            canvas.create_text(
                cx,
                y0 - 9,
                text=t_base,
                fill=LOGO_COLORS[t_base],
                font=("Consolas", 9, "bold"),
            )
        for i, f_base in enumerate(BASES):
            cy = y0 + (i + 0.5) * cell
            canvas.create_text(
                x0 - 10,
                cy,
                text=f_base,
                fill=LOGO_COLORS[f_base],
                font=("Consolas", 9, "bold"),
            )

        max_abs = 1.0
        if mode == "llm":
            vals = [abs(matrix[f][t]) for f in BASES for t in BASES]
            max_abs = max(max(vals), 1e-6)

        for i, f_base in enumerate(BASES):
            for j, t_base in enumerate(BASES):
                val = matrix[f_base][t_base]
                cx0 = x0 + j * cell
                cy0 = y0 + i * cell
                cx1 = cx0 + cell
                cy1 = cy0 + cell

                if mode == "prob":
                    intensity = min(max(val, 0.0), 1.0)
                    r = int(248 - intensity * 145)
                    g = int(250 - intensity * 85)
                    b = int(252 - intensity * 15)
                    fill = f"#{r:02x}{g:02x}{b:02x}"
                    txt_color = "#ffffff" if intensity > 0.58 else "#0f172a"
                    label = f"{val:.3f}" if val >= 0.001 or val == 0 else "0.00"
                else:
                    ratio = min(abs(val) / max_abs, 1.0)
                    if val >= 0:
                        r = int(245 - ratio * 185)
                        g = int(250 - ratio * 65)
                        b = int(245 - ratio * 165)
                    else:
                        r = int(254 - ratio * 25)
                        g = int(242 - ratio * 160)
                        b = int(242 - ratio * 160)
                    fill = f"#{r:02x}{g:02x}{b:02x}"
                    txt_color = "#ffffff" if ratio > 0.62 else "#0f172a"
                    label = f"{val:+.2f}"

                canvas.create_rectangle(
                    cx0, cy0, cx1, cy1, fill=fill, outline="#cbd5e1"
                )
                font_sz = 8 if cell >= 32 else 7
                canvas.create_text(
                    (cx0 + cx1) / 2,
                    (cy0 + cy1) / 2,
                    text=label,
                    fill=txt_color,
                    font=("Consolas", font_sz, "bold"),
                )
                self._matrix_cells.append(
                    {
                        "x0": cx0,
                        "y0": cy0,
                        "x1": cx1,
                        "y1": cy1,
                        "f_base": f_base,
                        "t_base": t_base,
                    }
                )

    def draw_matrix_heatmaps(self):
        canvas = self.matrix_canvas
        canvas.delete("all")
        self._matrix_cells = []

        if not self.has_scanned or not self.llm:
            w = max(canvas.winfo_width(), 440)
            h = max(canvas.winfo_height(), 160)
            canvas.create_text(
                w / 2,
                h / 2,
                text="4x4 Matrix P (Observed Tr), Matrix B (Expected Tr) & LLM = log2(P / B) will appear after scanning.",
                fill="#64748b",
                font=("Arial", 10),
            )
            return

        w = max(canvas.winfo_width(), 520)
        h = max(canvas.winfo_height(), 190)

        top_pad = 36
        bot_pad = 16
        avail_h = max(h - top_pad - bot_pad, 80)
        gap = 26
        left_margin = 22
        right_margin = 12
        max_grid_w = (w - left_margin - right_margin - 2 * gap) / 3.0
        size = max(72.0, min(avail_h, max_grid_w))

        total_w = 3 * size + 2 * gap + 18
        start_x = max(left_margin, (w - total_w) / 2 + 14)
        y0 = top_pad + max(0.0, (avail_h - size) / 2)

        self._draw_matrix_grid(
            canvas, start_x, y0, size, "Matrix P (Observed)", self.obs_probs, "prob"
        )
        self._draw_matrix_grid(
            canvas,
            start_x + size + gap,
            y0,
            size,
            "Matrix B (Expected)",
            self.exp_probs,
            "prob",
        )
        self._draw_matrix_grid(
            canvas,
            start_x + 2 * (size + gap),
            y0,
            size,
            "LLM = log2(P / B)",
            self.llm,
            "llm",
        )

    def _on_matrix_motion(self, event):
        if not self.has_scanned or not self._matrix_cells:
            return
        for cell in self._matrix_cells:
            if (
                cell["x0"] <= event.x <= cell["x1"]
                and cell["y0"] <= event.y <= cell["y1"]
            ):
                fb = cell["f_base"]
                tb = cell["t_base"]
                obs_cnt = self.obs_pair_counts[fb][tb]
                obs_nf = self.obs_from_counts[fb]
                exp_cnt = self.exp_pair_counts[fb][tb]
                exp_nf = self.exp_from_counts[fb]
                msg = (
                    f"Transition {fb} -> {tb}\n"
                    f"Matrix P (Observed): {obs_cnt}/{obs_nf} -> Tr = {self.obs_probs[fb][tb]:.4f}\n"
                    f"Matrix B (Expected): {exp_cnt}/{exp_nf} -> Tr = {self.exp_probs[fb][tb]:.4f}\n"
                    f"LLM = log2(P / B) = {self.llm[fb][tb]:+.4f}"
                )
                self._show_tooltip(event, msg)
                return
        self._hide_tooltip()

    def _on_canvas_click(self, event):
        if not self.has_scanned or not self.scores:
            return
        geom = getattr(self, "_chart_geom", None)
        if not geom:
            return
        cx = self.canvas.canvasx(event.x)
        idx = int((cx - geom["left"]) / geom["px_per_base"])
        if 0 <= idx < len(self.scores):
            self.selected_win = idx
            self.draw_chart()

    def _on_canvas_leave(self, _event=None):
        self._hide_tooltip()
        if self.hover_win is not None:
            self.hover_win = None
            self.draw_chart()

    def _on_canvas_motion(self, event):
        if not self.has_scanned or not self.scores:
            return
        geom = getattr(self, "_chart_geom", None)
        if not geom:
            return
        cx = self.canvas.canvasx(event.x)
        cy = self.canvas.canvasy(event.y)
        if cy < geom["top"] or cy > geom["bottom"] + 45:
            self._on_canvas_leave()
            return

        idx = int((cx - geom["left"]) / geom["px_per_base"])
        if idx < 0 or idx >= len(self.scores):
            self._on_canvas_leave()
            return

        if self.hover_win != idx:
            self.hover_win = idx
            self.draw_chart()

        sc = self.scores[idx]
        win = self.genome[idx : idx + self.width]
        msg = (
            f"Window #{idx + 1} (pos {idx + 1}-{idx + self.width})\n"
            f"Sequence: {win}\n"
            f"Score: {sc:.4f}"
        )
        self._show_tooltip(event, msg)

    def _show_tooltip(self, event, text):
        self._hide_tooltip()
        tip = tk.Toplevel(self.root)
        tip.wm_overrideredirect(True)
        tip.wm_geometry(f"+{event.x_root + 14}+{event.y_root + 10}")
        tk.Label(
            tip,
            text=text,
            background="#0f172a",
            foreground="#f8fafc",
            relief="solid",
            borderwidth=1,
            font=("Consolas", 9),
            padx=7,
            pady=4,
            justify="left",
        ).pack()
        self.tooltip_window = tip

    def _hide_tooltip(self, _event=None):
        if self.tooltip_window is not None:
            self.tooltip_window.destroy()
            self.tooltip_window = None

    def _on_hits_click(self, event):
        if not self._hit_positions:
            return
        index_str = self.hits_text.index(f"@{event.x},{event.y}")
        line_no = int(index_str.split(".")[0])
        if line_no in self._hit_positions:
            self.jump_to_window(self._hit_positions[line_no])

    def render_hits(self):
        n_win = len(self.scores)
        min_sc = min(self.scores)
        max_sc = max(self.scores)
        mean_sc = sum(self.scores) / n_win
        above = [
            (i, self.scores[i])
            for i in range(n_win)
            if self.scores[i] >= self.threshold
        ]
        above.sort(key=lambda item: item[1], reverse=True)

        ranked_all = sorted(
            range(n_win), key=lambda i: self.scores[i], reverse=True
        )[:25]

        self._hit_positions = {}
        lines = [
            f"Target: {self.genome_name}  |  Length: {len(self.genome):,} bp  |  "
            f"Window W = {self.width}  |  Windows: {n_win:,}",
            f"Letter Freqs -> {self._format_bg_summary()}",
            f"Score Summary -> Min: {min_sc:.4f}  |  Max: {max_sc:.4f}  |  "
            f"Mean: {mean_sc:.4f}  |  Hits (>= {self.threshold:g}): {len(above):,}",
            "-" * 78,
        ]

        if above:
            lines.append(
                f"Signals >= {self.threshold:g} (top {min(len(above), 50)} shown — click any row to jump on chart):"
            )
            for rank, (idx, sc) in enumerate(above[:50], start=1):
                win = self.genome[idx : idx + self.width]
                self._hit_positions[len(lines) + 1] = idx
                lines.append(
                    f"  {rank:>2}. Pos {idx + 1:>6}-{idx + self.width:<6}  "
                    f"Score: {sc:>9.4f}   [{win}]"
                )
        else:
            lines.append(
                f"No windows reached threshold {self.threshold:g}. Top positions (click to jump):"
            )
            for rank, idx in enumerate(ranked_all[:15], start=1):
                win = self.genome[idx : idx + self.width]
                self._hit_positions[len(lines) + 1] = idx
                lines.append(
                    f"  {rank:>2}. Pos {idx + 1:>6}-{idx + self.width:<6}  "
                    f"Score: {self.scores[idx]:>9.4f}   [{win}]"
                )

        self._set_text(self.hits_text, "\n".join(lines))

    def _format_4x4_table(self, title, matrix, fmt):
        col_headers = " ".join(f"{b:>9}" for b in BASES)
        rows = [title, "From\\To | " + col_headers, "--------+" + "-" * (10 * len(BASES))]
        for fb in BASES:
            vals = " ".join(format(matrix[fb][tb], fmt).rjust(9) for tb in BASES)
            rows.append(f"   {fb}    | {vals}")
        return rows

    def render_matrices(self):
        obs_len = sum(len(s) for s in self.obs_seqs)
        exp_len = sum(len(s) for s in self.exp_seqs)
        obs_nf = " | ".join(f"{b}:{self.obs_from_counts[b]}" for b in BASES)
        exp_nf = " | ".join(f"{b}:{self.exp_from_counts[b]}" for b in BASES)

        lines = [
            f"Model 1 - Matrix P (Observed): {len(self.obs_seqs)} seq(s), {obs_len:,} bp  |  counts(Nf): {obs_nf}",
            f"Model 2 - Matrix B (Expected): {len(self.exp_seqs)} seq(s), {exp_len:,} bp  |  counts(Nf): {exp_nf}",
            f"Target Genome Letter Frequencies ({self.bg_total:,} valid A/C/G/T bases): {self._format_bg_summary()}",
            "",
        ]
        lines.extend(
            self._format_4x4_table(
                "1A. MATRIX P (OBSERVED) DINUCLEOTIDE COUNTS  counts(Dft)",
                self.obs_pair_counts,
                "d",
            )
        )
        lines.append("")
        lines.extend(
            self._format_4x4_table(
                "1B. MATRIX P (OBSERVED) TRANSITION PROBABILITIES  Tr = counts(Dft) / counts(Nf)",
                self.obs_probs,
                ".4f",
            )
        )
        lines.append("")
        lines.extend(
            self._format_4x4_table(
                "2A. MATRIX B (EXPECTED) DINUCLEOTIDE COUNTS  counts(Dft)",
                self.exp_pair_counts,
                "d",
            )
        )
        lines.append("")
        lines.extend(
            self._format_4x4_table(
                "2B. MATRIX B (EXPECTED) TRANSITION PROBABILITIES  Tr = counts(Dft) / counts(Nf)",
                self.exp_probs,
                ".4f",
            )
        )
        lines.append("")
        lines.extend(
            self._format_4x4_table(
                "3. INTEGRATED LOG-LIKELIHOOD MATRIX  LLM = log2(P / B)",
                self.llm,
                "+.4f",
            )
        )

        self._set_text(self.matrices_text, "\n".join(lines))

    def render_windows(self):
        limit = min(len(self.scores), 1000)
        lines = [
            f"Showing {limit:,} of {len(self.scores):,} sliding windows (step = 1):"
        ]
        for idx in range(limit):
            win = self.genome[idx : idx + self.width]
            sc = self.scores[idx]
            flag = "  <-- SIGNAL" if sc >= self.threshold else ""
            lines.append(
                f"S{idx + 1:<5} ({idx + 1:>6}-{idx + self.width:<6})  {win}  ->  {sc:>9.4f}{flag}"
            )
        if len(self.scores) > limit:
            lines.append(f"... ({len(self.scores) - limit:,} more windows truncated)")
        self._set_text(self.windows_text, "\n".join(lines))


if __name__ == "__main__":
    window = tk.Tk()
    MotifScannerApp(window)
    window.mainloop()
