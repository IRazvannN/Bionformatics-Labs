import math
import random
import tkinter as tk
from tkinter import filedialog, messagebox, ttk
from tkinter.scrolledtext import ScrolledText


DEFAULT_GENOME_NAME = "Test_Sequence_S"
DEFAULT_GENOME = "AGTCAATGGCTAAGCCATTA"
DEFAULT_EXAMPLES = (
    "ATTCCGAAGTG\n"
    "TACGCAATCGA\n"
    "CGTGCTTACAG\n"
    "GTAATCTGAGC\n"
    "TGATCAGGCTA\n"
    "GACCTAAGGAT\n"
    "TCGATATGCCG"
)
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


def parse_examples(raw_text):
    lines = [
        "".join(line.split()).upper()
        for line in raw_text.splitlines()
        if line.strip()
    ]
    if not lines:
        raise ValueError("Enter at least one example motif sequence.")

    width = len(lines[0])
    if width < 2:
        raise ValueError("Example motif length must be at least 2 bases.")

    for idx, seq in enumerate(lines, start=1):
        if len(seq) != width:
            raise ValueError(
                f"Example #{idx} has length {len(seq)}, expected {width} "
                "(all examples must have the same length)."
            )
        invalid = sorted(set(seq) - set(BASES))
        if invalid:
            raise ValueError(
                f"Example #{idx} contains invalid bases ({', '.join(invalid)}). "
                "Use only A, C, G, T."
            )
    return lines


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


def build_matrices(examples, pseudocount=1e-6, bg=0.25):
    if pseudocount <= 0:
        raise ValueError("Pseudocount must be positive (> 0).")
    n_examples = len(examples)
    width = len(examples[0])

    counts = {b: [] for b in BASES}
    freqs = {b: [] for b in BASES}
    pwm = {b: [] for b in BASES}

    for col_idx in range(width):
        column = [seq[col_idx] for seq in examples]
        for base in BASES:
            raw_count = column.count(base)
            adj_count = float(pseudocount) if raw_count == 0 else float(raw_count)
            freq = adj_count / n_examples
            log_score = math.log(freq / bg)
            counts[base].append(adj_count)
            freqs[base].append(freq)
            pwm[base].append(log_score)

    return counts, freqs, pwm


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


def scan_genome(genome, pwm, width):
    if len(genome) < width:
        raise ValueError(
            f"Genome length ({len(genome)} bp) is shorter than motif window ({width} bp)."
        )

    n_windows = len(genome) - width + 1
    scores = []
    row_a = pwm["A"]
    row_c = pwm["C"]
    row_g = pwm["G"]
    row_t = pwm["T"]

    for start in range(n_windows):
        total = 0.0
        for j in range(width):
            ch = genome[start + j]
            if ch == "A":
                total += row_a[j]
            elif ch == "C":
                total += row_c[j]
            elif ch == "G":
                total += row_g[j]
            elif ch == "T":
                total += row_t[j]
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
        self.root.title("PWM DNA Motif Genome Scanner")
        self.root.geometry("1360x860")
        self.root.minsize(1040, 700)

        self.genome_name = DEFAULT_GENOME_NAME
        self.genome = DEFAULT_GENOME
        self.examples = []
        self.counts = {}
        self.freqs = {}
        self.pwm = {}
        self.bg_counts = {b: 0 for b in BASES}
        self.bg_freqs = {b: 0.0 for b in BASES}
        self.bg_total = 0
        self.scores = []
        self.width = 11
        self.threshold = 0.0
        self.has_scanned = False
        self.tooltip_window = None
        self.zoom_px = 18.0
        self.selected_win = None
        self.hover_win = None
        self._updating_zoom = False
        self._hit_positions = {}
        self._logo_panels = []

        self._build_ui()
        self._show_ready_state()

    def _build_ui(self):
        top = ttk.Frame(self.root, padding=(10, 8, 10, 6))
        top.pack(fill="x")

        setup_frame = ttk.Frame(top)
        setup_frame.pack(fill="x")
        setup_frame.columnconfigure(0, weight=2)
        setup_frame.columnconfigure(1, weight=1)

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

        ex_box = ttk.LabelFrame(
            setup_frame, text="Example Motif Sequences (Window = Length)", padding=8
        )
        ex_box.grid(row=0, column=1, sticky="nsew", padx=(6, 0))

        ex_top = ttk.Frame(ex_box)
        ex_top.pack(fill="x")
        ttk.Button(
            ex_top, text="Randomize (10x10)", command=self.randomize_examples
        ).pack(side="left", padx=(0, 6))
        ttk.Button(
            ex_top, text="Reset Defaults", command=self.reset_defaults
        ).pack(side="left")

        ex_scroll = ttk.Scrollbar(ex_box, orient="vertical")
        ex_scroll.pack(side="right", fill="y", pady=(6, 0))
        self.examples_text = tk.Text(
            ex_box,
            height=4,
            font=("Consolas", 10),
            wrap="none",
            yscrollcommand=ex_scroll.set,
        )
        self.examples_text.pack(fill="both", expand=True, pady=(6, 0))
        ex_scroll.config(command=self.examples_text.yview)
        self.examples_text.insert("1.0", DEFAULT_EXAMPLES)

        ctrl_bar = ttk.Frame(top, padding=(0, 8, 0, 0))
        ctrl_bar.pack(fill="x")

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
            length=140,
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
            text="Motif Scan Signal Chart & DNA Sequence Track",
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
            text="Letter Frequencies Logo (Motif Set vs Background)",
            padding=4,
        )
        self.logo_canvas = tk.Canvas(
            logo_box, background="#ffffff", highlightthickness=0
        )
        self.logo_canvas.pack(fill="both", expand=True)
        self.logo_canvas.bind("<Configure>", lambda _e: self.draw_logo())
        self.logo_canvas.bind("<Motion>", self._on_logo_motion)
        self.logo_canvas.bind("<Leave>", lambda _e: self._hide_tooltip())
        bottom_paned.add(logo_box, weight=5)

        notebook = ttk.Notebook(bottom_paned)
        tab_hits = ttk.Frame(notebook)
        tab_matrices = ttk.Frame(notebook)
        tab_windows = ttk.Frame(notebook)

        notebook.add(tab_hits, text="Signal Hits & Letter Freqs")
        notebook.add(tab_matrices, text="Count / Frequency / Log Matrices")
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
        self._logo_panels = []
        self.status_label.config(text="Not scanned yet", foreground="#475569")
        self.zoom_label.config(text="")
        self.draw_chart()
        self.draw_logo()
        ready_msg = (
            "READY TO SCAN\n"
            "------------------------------------------------------------------------\n"
            "1. Load a FASTA genome (or use the preloaded sequence S).\n"
            "2. Keep the 11-bp whiteboard examples, edit them, or click 'Randomize (10x10)'.\n"
            "3. Click 'Scan Genome' to build the matrices, motif logo, and signal chart."
        )
        self._set_text(self.hits_text, ready_msg)
        self._set_text(self.matrices_text, "Matrices will appear after clicking 'Scan Genome'.")
        self._set_text(self.windows_text, "Window scores will appear after clicking 'Scan Genome'.")

    def reset_defaults(self):
        self.genome_name = DEFAULT_GENOME_NAME
        self._loaded_full_seq = None
        self.genome_text.delete("1.0", tk.END)
        self.genome_text.insert("1.0", DEFAULT_GENOME)
        self.genome_info_label.config(
            text=f"{DEFAULT_GENOME_NAME} ({len(DEFAULT_GENOME):,} bp)"
        )
        self.examples_text.delete("1.0", tk.END)
        self.examples_text.insert("1.0", DEFAULT_EXAMPLES)
        self.pseudo_var.set(DEFAULT_PSEUDOCOUNT)
        self.thresh_var.set(DEFAULT_THRESHOLD)
        if self.has_scanned:
            self.run_scan()
        else:
            self._show_ready_state()

    def randomize_examples(self):
        random_seqs = [
            "".join(random.choice(BASES) for _ in range(10))
            for _ in range(10)
        ]
        self.examples_text.delete("1.0", tk.END)
        self.examples_text.insert("1.0", "\n".join(random_seqs))
        if self.has_scanned:
            self.run_scan()
        else:
            self.status_label.config(text="Generated 10x10 examples", foreground="#0f172a")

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
        self.status_label.config(text="FASTA loaded", foreground="#0f172a")
        if self.has_scanned:
            self.run_scan()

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
            pseudocount = float(self.pseudo_var.get().strip())
            threshold = float(self.thresh_var.get().strip())
            examples = parse_examples(self.examples_text.get("1.0", tk.END))
            g_name, genome = self._current_genome_sequence()
            counts, freqs, pwm = build_matrices(examples, pseudocount=pseudocount)
            bg_counts, bg_freqs, bg_total = compute_letter_frequencies(genome)
            width = len(examples[0])
            scores = scan_genome(genome, pwm, width)
        except ValueError as err:
            messagebox.showerror("Input Error", str(err), parent=self.root)
            return

        self.genome_name = g_name
        self.genome = genome
        self.examples = examples
        self.counts = counts
        self.freqs = freqs
        self.pwm = pwm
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
        self.draw_logo()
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

    def _draw_logo_panel(
        self, canvas, x_left, x_right, top, bottom, title, subtitle, columns, kind
    ):
        panel_mid = (x_left + x_right) / 2
        plot_left = x_left + 38
        plot_right = x_right - 10
        if plot_right <= plot_left + 30 or bottom <= top + 28:
            return

        canvas.create_rectangle(
            x_left,
            top - 28,
            x_right,
            top - 4,
            fill="#f1f5f9",
            outline="#cbd5e1",
        )
        canvas.create_text(
            panel_mid,
            top - 16,
            text=title,
            fill="#0f172a",
            font=("Arial", 9, "bold"),
        )
        canvas.create_text(
            panel_mid,
            bottom + 26,
            text=subtitle,
            fill="#475569",
            font=("Consolas", 8),
        )

        chart_h = bottom - top
        canvas.create_line(plot_left, top, plot_left, bottom, fill="#1e293b", width=1)
        canvas.create_line(plot_left, bottom, plot_right, bottom, fill="#1e293b", width=1)
        for frac in (0.25, 0.5, 0.75, 1.0):
            ty = bottom - frac * chart_h
            canvas.create_line(plot_left - 4, ty, plot_left, ty, fill="#1e293b", width=1)
        canvas.create_text(
            plot_left - 6, bottom, text="0", anchor="e", fill="#475569", font=("Consolas", 8)
        )
        canvas.create_text(
            plot_left - 6, top, text="Max", anchor="e", fill="#475569", font=("Consolas", 8)
        )

        n_cols = len(columns)
        col_w = (plot_right - plot_left) / max(n_cols, 1)

        for j, col_items in enumerate(columns):
            x0 = plot_left + j * col_w + 2
            x1 = plot_left + (j + 1) * col_w - 2
            cx = (x0 + x1) / 2

            sorted_items = sorted(col_items, key=lambda item: item[1])
            cur_y = bottom
            for base, freq in sorted_items:
                if freq < 0.005:
                    continue
                letter_h = freq * chart_h
                if letter_h < 5:
                    cur_y -= letter_h
                    continue
                mid_y = cur_y - letter_h / 2
                font_pt = max(6, min(int(letter_h * 0.72), int((x1 - x0) * 0.88)))
                canvas.create_text(
                    cx,
                    mid_y,
                    text=base,
                    fill=LOGO_COLORS[base],
                    font=("Arial", font_pt, "bold"),
                )
                cur_y -= letter_h

            canvas.create_text(
                cx,
                bottom + 11,
                text=str(j + 1),
                fill="#334155",
                font=("Consolas", 8),
            )

        self._logo_panels.append(
            {
                "kind": kind,
                "title": title,
                "plot_left": plot_left,
                "plot_right": plot_right,
                "top": top,
                "bottom": bottom,
                "col_w": col_w,
                "columns": columns,
            }
        )

    def draw_logo(self):
        canvas = self.logo_canvas
        canvas.delete("all")
        self._logo_panels = []

        if not self.has_scanned or not self.freqs:
            w = max(canvas.winfo_width(), 440)
            h = max(canvas.winfo_height(), 160)
            canvas.create_text(
                w / 2,
                h / 2,
                text="Motif Set & Background Letter Frequency Logos will appear after scanning.",
                fill="#64748b",
                font=("Arial", 10),
            )
            return

        w = max(canvas.winfo_width(), 520)
        h = max(canvas.winfo_height(), 180)
        top = 34
        bottom = h - 38
        if w < 180 or bottom <= top + 36:
            return

        motif_cols = [
            [(b, self.freqs[b][j]) for b in BASES] for j in range(self.width)
        ]
        bg_col = [(b, self.bg_freqs.get(b, 0.0)) for b in BASES]
        bg_cols = [bg_col for _ in range(self.width)]

        bg_summary = " ".join(
            f"{b}:{self.bg_freqs.get(b, 0.0) * 100:.1f}%" for b in BASES
        )

        if w >= 360:
            gap = 12
            half = (w - 20 - gap) / 2
            left_x0 = 10
            left_x1 = left_x0 + half
            right_x0 = left_x1 + gap
            right_x1 = w - 10
            self._draw_logo_panel(
                canvas,
                left_x0,
                left_x1,
                top,
                bottom,
                "Motif set",
                f"{len(self.examples)} examples | W = {self.width}",
                motif_cols,
                "motif",
            )
            self._draw_logo_panel(
                canvas,
                right_x0,
                right_x1,
                top,
                bottom,
                "Background",
                bg_summary,
                bg_cols,
                "background",
            )
        else:
            self._draw_logo_panel(
                canvas,
                8,
                w - 8,
                top,
                bottom,
                "Motif set",
                bg_summary,
                motif_cols,
                "motif",
            )

    def _on_logo_motion(self, event):
        if not self.has_scanned or not self._logo_panels:
            return
        for panel in self._logo_panels:
            if (
                panel["plot_left"] <= event.x <= panel["plot_right"]
                and panel["top"] <= event.y <= panel["bottom"] + 16
            ):
                col_idx = int((event.x - panel["plot_left"]) / panel["col_w"])
                if 0 <= col_idx < len(panel["columns"]):
                    if panel["kind"] == "motif":
                        lines = [f"Motif Set - Position {col_idx + 1} (N={len(self.examples)})"]
                        for b in BASES:
                            cnt = self.counts[b][col_idx]
                            cnt_str = f"{int(cnt)}" if cnt >= 1.0 else f"{cnt:.1e}"
                            lines.append(
                                f"  {b}: {self.freqs[b][col_idx] * 100:5.1f}%  (count {cnt_str})"
                            )
                    else:
                        lines = [f"Background Genome Frequencies ({self.bg_total:,} bases)"]
                        for b in BASES:
                            lines.append(
                                f"  {b}: {self.bg_freqs[b] * 100:5.1f}%  ({self.bg_counts[b]:,})"
                            )
                    self._show_tooltip(event, "\n".join(lines))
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

    def render_matrices(self):
        col_headers = " ".join(f"{j + 1:>9}" for j in range(self.width))
        lines = [
            f"Examples Used: {len(self.examples)}  |  Window Length: {self.width}",
            f"Background Genome Letter Frequencies ({self.bg_total:,} valid A/C/G/T bases): {self._format_bg_summary()}",
            "",
            "1. COUNT MATRIX (0 replaced with pseudocount)",
            "Base | " + col_headers,
            "-----+" + "-" * (10 * self.width),
        ]
        for base in BASES:
            vals = " ".join(
                f"{self.counts[base][j]:>9.0f}"
                if self.counts[base][j] >= 1.0
                else f"{self.counts[base][j]:>9.1e}"
                for j in range(self.width)
            )
            lines.append(f"  {base}  | {vals}")

        lines.extend(
            [
                "",
                "2. RELATIVE FREQUENCY MATRIX (Count / N)",
                "Base | " + col_headers,
                "-----+" + "-" * (10 * self.width),
            ]
        )
        for base in BASES:
            vals = " ".join(
                f"{self.freqs[base][j]:>9.4f}"
                if self.freqs[base][j] >= 1e-4
                else f"{self.freqs[base][j]:>9.2e}"
                for j in range(self.width)
            )
            lines.append(f"  {base}  | {vals}")

        lines.extend(
            [
                "",
                "3. LOG-LIKELIHOOD MATRIX  ln(Freq / 0.25)",
                "Base | " + col_headers,
                "-----+" + "-" * (10 * self.width),
            ]
        )
        for base in BASES:
            vals = " ".join(f"{self.pwm[base][j]:>9.4f}" for j in range(self.width))
            lines.append(f"  {base}  | {vals}")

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
