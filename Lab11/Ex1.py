import math
import random
import tkinter as tk
from tkinter import messagebox, ttk
from tkinter.scrolledtext import ScrolledText


STATES = ("A", "B", "C", "D")
STATE_COLORS = {
    "A": "#16a34a",
    "B": "#2563eb",
    "C": "#d97706",
    "D": "#dc2626",
}
STATE_BG = {
    "A": "#dcfce7",
    "B": "#dbeafe",
    "C": "#fef3c7",
    "D": "#fee2e2",
}


def parse_numeric_sequence(raw_text):
    cleaned = raw_text.replace(",", " ").replace(";", " ").split()
    if len(cleaned) < 2:
        raise ValueError("Enter at least 2 numeric values for sequence S.")
    values = []
    for tok in cleaned:
        try:
            num = float(tok)
        except ValueError as err:
            raise ValueError(f"Invalid number in S: '{tok}'") from err
        values.append(int(num) if num.is_integer() else num)
    return values


def discretize_sequence(values):
    n_states = len(STATES)
    min_val = min(values)
    max_val = max(values)
    span = max_val - min_val
    step = span / n_states

    bounds = [min_val + k * step for k in range(n_states + 1)]
    state_seq = []
    d_values = []

    for val in values:
        if step == 0:
            d_val = 0
            state = "A"
        else:
            d_val = math.floor((val - max_val) / step)
            if val <= bounds[1]:
                state = "A"
            elif val <= bounds[2]:
                state = "B"
            elif val <= bounds[3]:
                state = "C"
            else:
                state = "D"
        d_values.append(d_val)
        state_seq.append(state)

    return {
        "values": values,
        "min_val": min_val,
        "max_val": max_val,
        "span": span,
        "f_n": step,
        "bounds": bounds,
        "d_values": d_values,
        "s_prime": state_seq,
    }


def build_markov_model(state_seq):
    counts = {f_st: {t_st: 0 for t_st in STATES} for f_st in STATES}
    row_totals = {st: 0 for st in STATES}
    state_counts = {st: state_seq.count(st) for st in STATES}

    for idx in range(len(state_seq) - 1):
        cur_st = state_seq[idx]
        nxt_st = state_seq[idx + 1]
        counts[cur_st][nxt_st] += 1
        row_totals[cur_st] += 1

    probs = {f_st: {} for f_st in STATES}
    intervals = {}

    for f_st in STATES:
        total = row_totals[f_st]
        row_iv = []
        acc = 0.0
        for t_st in STATES:
            p = (counts[f_st][t_st] / total) if total > 0 else 0.0
            probs[f_st][t_st] = p
            if p > 0:
                row_iv.append((t_st, acc, acc + p))
                acc += p
        if row_iv:
            last_st, last_lo, _ = row_iv[-1]
            row_iv[-1] = (last_st, last_lo, 1.0)
        intervals[f_st] = row_iv

    return {
        "counts": counts,
        "row_totals": row_totals,
        "state_counts": state_counts,
        "probs": probs,
        "intervals": intervals,
    }


def generate_markov_sequence(model, disc_info, out_len, start_state=None):
    if out_len < 1:
        raise ValueError("Output length must be at least 1.")

    s_prime = disc_info["s_prime"]
    intervals = model["intervals"]
    state_counts = model["state_counts"]
    present_states = [st for st in STATES if state_counts[st] > 0]
    if not present_states:
        present_states = list(STATES)

    if start_state in STATES:
        current = start_state
    else:
        current = s_prime[0]

    out_states = [current]
    steps = []
    bounds = disc_info["bounds"]

    for step_idx in range(1, out_len):
        roll = random.random()
        row_iv = intervals[current]
        fallback = False
        if row_iv:
            chosen = row_iv[-1][0]
            for st, lo, hi in row_iv:
                if lo <= roll < hi:
                    chosen = st
                    break
        else:
            fallback = True
            chosen = random.choice(present_states)

        st_pos = STATES.index(chosen)
        lo_b = bounds[st_pos]
        hi_b = bounds[st_pos + 1]
        steps.append(
            {
                "step": step_idx,
                "from_state": current,
                "roll": roll,
                "to_state": chosen,
                "fallback": fallback,
                "band": (lo_b, hi_b),
            }
        )
        out_states.append(chosen)
        current = chosen

    return out_states, steps


class MarkovGeneratorApp:
    def __init__(self, root):
        self.root = root
        self.root.title("Lab 11 - 4-State Markov Chain Generator (A, B, C, D)")
        self.root.geometry("1340x860")
        self.root.minsize(1040, 700)

        self.disc = None
        self.model = None
        self.out_states = []
        self.gen_steps = []
        self.tooltip_window = None
        self._chart_points = []

        self._build_ui()
        self._show_ready_state()

    def _build_ui(self):
        top = ttk.Frame(self.root, padding=(10, 8, 10, 6))
        top.pack(fill="x")

        seq_frame = ttk.LabelFrame(
            top, text="1. Numeric Sequence S & Generator Window", padding=8
        )
        seq_frame.pack(fill="x")

        row1 = ttk.Frame(seq_frame)
        row1.pack(fill="x")

        ttk.Label(row1, text="Length:").pack(side="left")
        self.len_var = tk.StringVar(value="")
        ttk.Entry(row1, textvariable=self.len_var, width=5).pack(
            side="left", padx=(4, 10)
        )

        ttk.Label(row1, text="Window Min:").pack(side="left")
        self.low_var = tk.StringVar(value="")
        ttk.Entry(row1, textvariable=self.low_var, width=6).pack(
            side="left", padx=(4, 10)
        )

        ttk.Label(row1, text="Window Max:").pack(side="left")
        self.high_var = tk.StringVar(value="")
        ttk.Entry(row1, textvariable=self.high_var, width=6).pack(
            side="left", padx=(4, 10)
        )

        ttk.Button(
            row1, text="Generate Random S", command=self.generate_random_s
        ).pack(side="left", padx=(0, 14))

        ttk.Label(row1, text="OUT Length:").pack(side="left")
        self.out_len_var = tk.StringVar(value="")
        ttk.Entry(row1, textvariable=self.out_len_var, width=5).pack(
            side="left", padx=(4, 10)
        )

        ttk.Label(row1, text="Start State:").pack(side="left")
        self.start_var = tk.StringVar(value="Auto (S'[0])")
        ttk.Combobox(
            row1,
            textvariable=self.start_var,
            values=("Auto (S'[0])", "A", "B", "C", "D"),
            state="readonly",
            width=12,
        ).pack(side="left", padx=(4, 10))

        ttk.Button(
            row1, text="Analyze & Generate", command=self.run_analysis
        ).pack(side="left", padx=(0, 6))
        ttk.Button(
            row1, text="Re-Roll OUT", command=self.reroll_output
        ).pack(side="left")

        row2 = ttk.Frame(seq_frame, padding=(0, 6, 0, 0))
        row2.pack(fill="x")
        ttk.Label(row2, text="Sequence S:", font=("Arial", 9, "bold")).pack(
            side="left", padx=(0, 6)
        )
        self.s_entry = ttk.Entry(row2, font=("Consolas", 10))
        self.s_entry.pack(side="left", fill="x", expand=True)
        self.s_entry.bind("<Return>", lambda _e: self.run_analysis())

        self.status_label = ttk.Label(
            row2, text="", font=("Arial", 9, "bold"), padding=(10, 0, 0, 0)
        )
        self.status_label.pack(side="right")

        main_paned = ttk.PanedWindow(self.root, orient="vertical")
        main_paned.pack(fill="both", expand=True, padx=10, pady=(0, 10))

        visual_paned = ttk.PanedWindow(main_paned, orient="horizontal")

        chart_box = ttk.LabelFrame(
            visual_paned,
            text="2. Sequence S Discretization Graph (4 States: A, B, C, D)",
            padding=4,
        )
        self.chart_canvas = tk.Canvas(
            chart_box, background="#ffffff", highlightthickness=0
        )
        self.chart_canvas.pack(fill="both", expand=True)
        self.chart_canvas.bind("<Configure>", lambda _e: self.draw_chart())
        self.chart_canvas.bind("<Motion>", self._on_chart_motion)
        self.chart_canvas.bind("<Leave>", lambda _e: self._hide_tooltip())
        visual_paned.add(chart_box, weight=3)

        matrix_box = ttk.LabelFrame(
            visual_paned,
            text="3. Markov Transition Matrix & State Intervals",
            padding=4,
        )
        self.matrix_canvas = tk.Canvas(
            matrix_box, background="#ffffff", highlightthickness=0
        )
        self.matrix_canvas.pack(fill="both", expand=True)
        self.matrix_canvas.bind("<Configure>", lambda _e: self.draw_matrix_panel())
        visual_paned.add(matrix_box, weight=2)

        main_paned.add(visual_paned, weight=3)

        notebook = ttk.Notebook(main_paned)
        tab_summary = ttk.Frame(notebook)
        tab_matrix = ttk.Frame(notebook)
        tab_out = ttk.Frame(notebook)

        notebook.add(tab_summary, text="S, f(n), S' & D(i) Table")
        notebook.add(tab_matrix, text="Transition Matrix & Intervals")
        notebook.add(tab_out, text="Markov Generator Output (OUT)")

        self.summary_text = ScrolledText(
            tab_summary, height=11, wrap="none", state="disabled", font=("Consolas", 10)
        )
        self.summary_text.pack(fill="both", expand=True, padx=4, pady=4)

        self.matrix_text = ScrolledText(
            tab_matrix, height=11, wrap="none", state="disabled", font=("Consolas", 10)
        )
        self.matrix_text.pack(fill="both", expand=True, padx=4, pady=4)

        self.out_text = ScrolledText(
            tab_out, height=11, wrap="word", state="disabled", font=("Consolas", 10)
        )
        self.out_text.pack(fill="both", expand=True, padx=4, pady=4)

        main_paned.add(notebook, weight=2)

    def _set_text(self, widget, text):
        widget.config(state="normal")
        widget.delete("1.0", tk.END)
        widget.insert("1.0", text)
        widget.config(state="disabled")

    def _show_ready_state(self):
        self.disc = None
        self.model = None
        self.out_states = []
        self.gen_steps = []
        self._chart_points = []
        self.status_label.config(text="Waiting for input")
        self.draw_chart()
        self.draw_matrix_panel()
        self._set_text(
            self.summary_text,
            "Enter Length, Window Min, Window Max and click 'Generate Random S',\n"
            "or type your own Sequence S and click 'Analyze & Generate'.",
        )
        self._set_text(
            self.matrix_text,
            "Transition matrix and cumulative intervals will appear after analysis.",
        )
        self._set_text(
            self.out_text,
            "Generated Markov sequence OUT will appear after analysis.",
        )

    def generate_random_s(self):
        try:
            length_str = self.len_var.get().strip()
            low_str = self.low_var.get().strip()
            high_str = self.high_var.get().strip()
            if not length_str or not low_str or not high_str:
                raise ValueError("Enter Length, Window Min, and Window Max first.")
            length = int(length_str)
            low = int(float(low_str))
            high = int(float(high_str))
            if length < 2:
                raise ValueError("Sequence length must be at least 2.")
            if low >= high:
                raise ValueError("Window Min must be strictly less than Window Max.")
        except ValueError as err:
            messagebox.showerror("Generator Error", str(err), parent=self.root)
            return

        vals = [random.randint(low, high) for _ in range(length)]
        self.s_entry.delete(0, tk.END)
        self.s_entry.insert(0, ", ".join(str(v) for v in vals))
        if not self.out_len_var.get().strip():
            self.out_len_var.set(str(length))
        self.run_analysis()

    def run_analysis(self):
        self._hide_tooltip()
        try:
            values = parse_numeric_sequence(self.s_entry.get())
            out_str = self.out_len_var.get().strip()
            out_len = int(out_str) if out_str else len(values)
            disc = discretize_sequence(values)
            model = build_markov_model(disc["s_prime"])
            start_choice = self.start_var.get()
            start_st = start_choice if start_choice in STATES else None
            out_states, steps = generate_markov_sequence(
                model, disc, out_len, start_state=start_st
            )
        except ValueError as err:
            messagebox.showerror("Input Error", str(err), parent=self.root)
            return

        self.disc = disc
        self.model = model
        self.out_states = out_states
        self.gen_steps = steps

        self.status_label.config(
            text=f"|S| = {len(values)} | min={disc['min_val']:g} max={disc['max_val']:g} | f(4)={disc['f_n']:.2f}"
        )

        self.draw_chart()
        self.draw_matrix_panel()
        self.render_summary()
        self.render_matrix_text()
        self.render_output_text()

    def reroll_output(self):
        if not self.disc or not self.model:
            self.run_analysis()
            return
        try:
            out_len = int(self.out_len_var.get().strip())
            start_choice = self.start_var.get()
            start_st = start_choice if start_choice in STATES else None
            out_states, steps = generate_markov_sequence(
                self.model, self.disc, out_len, start_state=start_st
            )
        except ValueError as err:
            messagebox.showerror("Generator Error", str(err), parent=self.root)
            return

        self.out_states = out_states
        self.gen_steps = steps
        self.render_output_text()

    def draw_chart(self):
        canvas = self.chart_canvas
        canvas.delete("all")
        self._chart_points = []
        if not self.disc:
            w = max(canvas.winfo_width(), 540)
            h = max(canvas.winfo_height(), 280)
            canvas.create_text(
                w / 2,
                h / 2,
                text="Enter Sequence S or generate random numbers above to view the 4-state graph.",
                fill="#64748b",
                font=("Arial", 10),
            )
            return

        w = max(canvas.winfo_width(), 540)
        h = max(canvas.winfo_height(), 280)
        left = 68
        right = w - 62
        top = 28
        bottom = h - 42
        if right <= left + 40 or bottom <= top + 40:
            return

        values = self.disc["values"]
        min_v = self.disc["min_val"]
        max_v = self.disc["max_val"]
        bounds = self.disc["bounds"]
        s_prime = self.disc["s_prime"]
        d_values = self.disc["d_values"]

        span = max_v - min_v
        if span == 0:
            y_lo = min_v - 1.0
            y_hi = max_v + 1.0
        else:
            y_lo = min_v
            y_hi = max_v

        def map_y(val):
            return bottom - ((val - y_lo) / (y_hi - y_lo)) * (bottom - top)

        for idx, st in enumerate(STATES):
            y_bot = map_y(bounds[idx]) if span > 0 else bottom - idx * (bottom - top) / 4
            y_top = map_y(bounds[idx + 1]) if span > 0 else bottom - (idx + 1) * (bottom - top) / 4
            canvas.create_rectangle(
                left, y_top, right, y_bot, fill=STATE_BG[st], outline=""
            )
            canvas.create_line(left, y_top, right, y_top, fill="#94a3b8", dash=(4, 3))
            canvas.create_text(
                right + 28,
                (y_top + y_bot) / 2,
                text=st,
                fill=STATE_COLORS[st],
                font=("Arial", 12, "bold"),
            )

        for k in range(5):
            bv = bounds[k]
            by = map_y(bv) if span > 0 else bottom - k * (bottom - top) / 4
            canvas.create_text(
                left - 8,
                by,
                text=f"{bv:g}",
                anchor="e",
                fill="#1e293b",
                font=("Consolas", 9, "bold"),
            )

        canvas.create_line(left, top, left, bottom, fill="#0f172a", width=2)
        canvas.create_line(left, bottom, right, bottom, fill="#0f172a", width=2)

        n_pts = len(values)
        x_step = (right - left) / max(n_pts - 1, 1)
        coords = []
        for idx, val in enumerate(values):
            px = left + idx * x_step if n_pts > 1 else (left + right) / 2
            py = map_y(val)
            coords.append((px, py))

        for idx in range(len(coords) - 1):
            canvas.create_line(
                coords[idx][0],
                coords[idx][1],
                coords[idx + 1][0],
                coords[idx + 1][1],
                fill="#0f172a",
                width=2,
            )

        label_stride = max(1, n_pts // 16)
        for idx, (px, py) in enumerate(coords):
            st = s_prime[idx]
            val = values[idx]
            col = STATE_COLORS[st]
            canvas.create_oval(
                px - 5, py - 5, px + 5, py + 5, fill=col, outline="#ffffff", width=1.5
            )
            if idx % label_stride == 0 or idx == n_pts - 1:
                canvas.create_text(
                    px,
                    bottom + 14,
                    text=str(idx + 1),
                    fill="#334155",
                    font=("Consolas", 9),
                )
                canvas.create_text(
                    px,
                    bottom + 28,
                    text=st,
                    fill=col,
                    font=("Consolas", 9, "bold"),
                )
            if n_pts <= 20:
                canvas.create_text(
                    px,
                    py - 12,
                    text=f"{val:g}",
                    fill="#0f172a",
                    font=("Consolas", 8, "bold"),
                )
            self._chart_points.append(
                {
                    "x": px,
                    "y": py,
                    "idx": idx + 1,
                    "val": val,
                    "d_val": d_values[idx],
                    "state": st,
                }
            )

        canvas.create_text(
            (left + right) / 2,
            13,
            text=f"S' = {''.join(s_prime)}   |   f(4) = ({max_v:g} - {min_v:g}) / 4 = {self.disc['f_n']:.2f}",
            fill="#0f172a",
            font=("Consolas", 10, "bold"),
        )

    def draw_matrix_panel(self):
        canvas = self.matrix_canvas
        canvas.delete("all")
        if not self.model:
            w = max(canvas.winfo_width(), 380)
            h = max(canvas.winfo_height(), 280)
            canvas.create_text(
                w / 2,
                h / 2,
                text="4x4 Markov Transition Matrix & Intervals\nwill appear after analysis.",
                fill="#64748b",
                font=("Arial", 10),
                justify="center",
            )
            return

        w = max(canvas.winfo_width(), 380)
        h = max(canvas.winfo_height(), 280)

        probs = self.model["probs"]
        intervals = self.model["intervals"]

        grid_size = min(w - 90, int(h * 0.50), 190)
        grid_size = max(grid_size, 108)
        x0 = (w - grid_size) / 2 + 10
        y0 = 34
        cell = grid_size / 4.0

        canvas.create_text(
            w / 2,
            12,
            text="Transition Probability Matrix P(From -> To)",
            fill="#0f172a",
            font=("Arial", 9, "bold"),
        )

        for j, t_st in enumerate(STATES):
            canvas.create_text(
                x0 + (j + 0.5) * cell,
                y0 - 8,
                text=t_st,
                fill=STATE_COLORS[t_st],
                font=("Consolas", 9, "bold"),
            )
        for i, f_st in enumerate(STATES):
            canvas.create_text(
                x0 - 12,
                y0 + (i + 0.5) * cell,
                text=f_st,
                fill=STATE_COLORS[f_st],
                font=("Consolas", 9, "bold"),
            )

        for i, f_st in enumerate(STATES):
            for j, t_st in enumerate(STATES):
                p = probs[f_st][t_st]
                cx0 = x0 + j * cell
                cy0 = y0 + i * cell
                cx1 = cx0 + cell
                cy1 = cy0 + cell
                r = int(248 - p * 155)
                g = int(250 - p * 95)
                b = int(252 - p * 18)
                fill = f"#{r:02x}{g:02x}{b:02x}"
                txt_col = "#ffffff" if p > 0.58 else "#0f172a"
                canvas.create_rectangle(
                    cx0, cy0, cx1, cy1, fill=fill, outline="#cbd5e1"
                )
                canvas.create_text(
                    (cx0 + cx1) / 2,
                    (cy0 + cy1) / 2,
                    text=f"{p:.2f}",
                    fill=txt_col,
                    font=("Consolas", 9, "bold"),
                )

        bar_top = y0 + grid_size + 26
        bar_left = 44
        bar_right = w - 24
        bar_w = max(bar_right - bar_left, 100)
        avail_h = max(h - bar_top - 12, 80)
        row_h = min(avail_h / 4.0, 32.0)

        canvas.create_text(
            w / 2,
            bar_top - 11,
            text="Cumulative Random Intervals [0.0 .. 1.0]",
            fill="#0f172a",
            font=("Arial", 9, "bold"),
        )

        for i, f_st in enumerate(STATES):
            ry0 = bar_top + i * row_h + 3
            ry1 = ry0 + row_h - 8
            canvas.create_text(
                bar_left - 14,
                (ry0 + ry1) / 2,
                text=f_st,
                fill=STATE_COLORS[f_st],
                font=("Consolas", 9, "bold"),
            )
            row_iv = intervals[f_st]
            if not row_iv:
                canvas.create_rectangle(
                    bar_left, ry0, bar_right, ry1, fill="#f1f5f9", outline="#cbd5e1"
                )
                canvas.create_text(
                    (bar_left + bar_right) / 2,
                    (ry0 + ry1) / 2,
                    text="No outgoing transitions (fallback)",
                    fill="#64748b",
                    font=("Consolas", 8),
                )
            else:
                for t_st, lo, hi in row_iv:
                    sx0 = bar_left + lo * bar_w
                    sx1 = bar_left + hi * bar_w
                    canvas.create_rectangle(
                        sx0,
                        ry0,
                        sx1,
                        ry1,
                        fill=STATE_BG[t_st],
                        outline=STATE_COLORS[t_st],
                        width=1.5,
                    )
                    if sx1 - sx0 >= 28:
                        canvas.create_text(
                            (sx0 + sx1) / 2,
                            (ry0 + ry1) / 2,
                            text=f"{t_st} ({hi - lo:.2f})",
                            fill="#0f172a",
                            font=("Consolas", 8, "bold"),
                        )

    def _on_chart_motion(self, event):
        if not self._chart_points:
            return
        nearest = None
        best_dist = 18.0
        for pt in self._chart_points:
            dist = ((pt["x"] - event.x) ** 2 + (pt["y"] - event.y) ** 2) ** 0.5
            if dist < best_dist:
                best_dist = dist
                nearest = pt
        if nearest is not None:
            msg = (
                f"Index i = {nearest['idx']}\n"
                f"S({nearest['idx']}) = {nearest['val']:g}\n"
                f"D({nearest['val']:g}) = {nearest['d_val']}\n"
                f"State = {nearest['state']}"
            )
            self._show_tooltip(event, msg)
        else:
            self._hide_tooltip()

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

    def render_summary(self):
        d = self.disc
        b = d["bounds"]
        lines = [
            f"Original Sequence S ({len(d['values'])} values): {', '.join(f'{v:g}' for v in d['values'])}",
            f"min(S) = {d['min_val']:g}  |  max(S) = {d['max_val']:g}  |  Range = max(S) - min(S) = {d['span']:g}",
            f"f(4) = (max(S) - min(S)) / 4 = {d['span']:g} / 4 = {d['f_n']:.4f}",
            "",
            "State Discretization Bands:",
            f"  State A: [{b[0]:g}, {b[1]:g}]   (D in [-4.00, -3.00])",
            f"  State B: ({b[1]:g}, {b[2]:g}]   (D in (-3.00, -2.00])",
            f"  State C: ({b[2]:g}, {b[3]:g}]   (D in (-2.00, -1.00])",
            f"  State D: ({b[3]:g}, {b[4]:g}]   (D in (-1.00,  0.00])",
            "",
            f"Symbolic Sequence S' = {''.join(d['s_prime'])}",
            "",
            "D(i) = floor((S(i) - max(S')) / f(n))  for every value in S:",
            "  Idx  |    S(i)  |   Label    |  D(S(i)) = floor((S(i) - max) / f(4))  | State",
            "-------+----------+------------+----------------------------------------+------",
        ]
        for idx, (val, d_val, st) in enumerate(
            zip(d["values"], d["d_values"], d["s_prime"]), start=1
        ):
            lbl = f"D({val:g})"
            formula = f"floor(({val:g} - {d['max_val']:g}) / {d['f_n']:.2f}) = {d_val}"
            lines.append(
                f"  {idx:>3}  | {val:>8g} | {lbl:<10} | {formula:<38} |   {st}"
            )
        self._set_text(self.summary_text, "\n".join(lines))

    def render_matrix_text(self):
        m = self.model
        col_hdr = " ".join(f"{st:>8}" for st in STATES)
        lines = [
            f"State Counts in S':  "
            + "  |  ".join(f"{st} = {m['state_counts'][st]}" for st in STATES),
            "",
            "1. TRANSITION COUNTS MATRIX  counts(From -> To)",
            "From\\To | " + col_hdr + "  |  Row Sum",
            "--------+-------------------------------------+---------",
        ]
        for f_st in STATES:
            vals = " ".join(f"{m['counts'][f_st][t_st]:>8d}" for t_st in STATES)
            lines.append(f"   {f_st}    | {vals}  | {m['row_totals'][f_st]:>8d}")

        lines.extend(
            [
                "",
                "2. TRANSITION PROBABILITY MATRIX  P(From -> To)",
                "From\\To | " + col_hdr,
                "--------+-------------------------------------",
            ]
        )
        for f_st in STATES:
            vals = " ".join(f"{m['probs'][f_st][t_st]:>8.4f}" for t_st in STATES)
            lines.append(f"   {f_st}    | {vals}")

        lines.extend(["", "3. CUMULATIVE INTERVALS FOR MARKOV GENERATOR"])
        for f_st in STATES:
            iv = m["intervals"][f_st]
            if not iv:
                lines.append(f"  {f_st}: (no outgoing transitions in S' -> uniform fallback)")
            else:
                parts = [f"{st}: [{lo:.2f}, {hi:.2f})" for st, lo, hi in iv]
                lines.append(f"  {f_st}: " + "  |  ".join(parts))

        self._set_text(self.matrix_text, "\n".join(lines))

    def render_output_text(self):
        out_str = "".join(self.out_states)
        dist = "  |  ".join(
            f"{st} = {self.out_states.count(st)}" for st in STATES
        )
        lines = [
            f"Generated Sequence OUT (length {len(self.out_states)}):",
            f"  {out_str}",
            "",
            f"Generated State Distribution:  {dist}",
            "",
            "Step-by-Step Markov Generation Trace:",
            " Step | From | Roll [0..1) |  To | Numeric Band [low, high]",
            "------+------+-------------+-----+--------------------------",
        ]
        for step in self.gen_steps:
            lo_b, hi_b = step["band"]
            note = " (fallback)" if step["fallback"] else ""
            lines.append(
                f"  {step['step']:>3} |  {step['from_state']}   |   {step['roll']:8.4f}  |  {step['to_state']}  | [{lo_b:6.2f}, {hi_b:6.2f}]{note}"
            )
        self._set_text(self.out_text, "\n".join(lines))


if __name__ == "__main__":
    window = tk.Tk()
    MarkovGeneratorApp(window)
    window.mainloop()
