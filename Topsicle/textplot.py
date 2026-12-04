# Topsicle: small text plots for the terminal and the log file


def trc_length_plot(trc, lengths, coeffs, turning_point, width=40, height=12):
    """Text scatter of telomere length (y) against TRC (x) with the fitted quadratic.

    '.', ':' and '#' mark few, some and many reads; '*' is the fitted curve and '^'
    under the axis marks the turning point of the curve when it lies inside the plot.
    Returns the plot as a string, or None when there is nothing to draw.
    """
    trc = [float(v) for v in trc]
    lengths = [float(v) for v in lengths]
    if len(trc) < 3:
        return None
    a, b, c = coeffs
    x0, x1 = min(trc), max(trc)
    ordered = sorted(lengths)
    y0, y1 = 0.0, ordered[min(len(ordered) - 1, int(0.99 * len(ordered)))]
    if x1 <= x0 or y1 <= y0:
        return None

    def col_of(x):
        return min(width - 1, max(0, int((x - x0) / (x1 - x0) * (width - 1) + 0.5)))

    def row_of(y):
        return min(height - 1, max(0, int((min(y, y1) - y0) / (y1 - y0) * (height - 1) + 0.5)))

    counts = [[0] * width for _ in range(height)]
    for x, y in zip(trc, lengths):
        counts[row_of(y)][col_of(x)] += 1
    top = max(max(row) for row in counts)
    grid = [[" "] * width for _ in range(height)]
    for r in range(height):
        for col in range(width):
            n = counts[r][col]
            if n:
                grid[r][col] = "." if n <= top * 0.15 else (":" if n <= top * 0.45 else "#")
    for col in range(width):
        x = x0 + (x1 - x0) * col / (width - 1)
        y = a * x * x + b * x + c
        if y0 <= y <= y1:
            grid[row_of(y)][col] = "*"

    lines = []
    for r in range(height - 1, -1, -1):
        if r in (0, height // 2, height - 1):
            label = f"{(y0 + (y1 - y0) * r / (height - 1)) / 1000:4.1f}k"
        else:
            label = "     "
        lines.append(f"{label}|{''.join(grid[r])}".rstrip())
    lines.append("     +" + "-" * width)
    if x0 <= turning_point <= x1:
        lines.append("      " + " " * col_of(turning_point) + "^")
    lines.append(f"      {x0:.2f}{' ' * (width - 8)}{x1:.2f}")
    lines.append("      TRC   . : # reads   * fit   ^ turning point")
    return "\n".join(lines)
