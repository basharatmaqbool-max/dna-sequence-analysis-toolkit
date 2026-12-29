# Sequence Alignment and Evolutionary Tree (UPGMA)
# Uses only built-in Python libraries (works on Pydroid 3)

MATCH = 1
MISMATCH = -1
GAP = -2


def align_pair(seq1, seq2):
    m, n = len(seq1), len(seq2)
    dp = [[0] * (n + 1) for _ in range(m + 1)]

    for i in range(m + 1):
        dp[i][0] = i * GAP
    for j in range(n + 1):
        dp[0][j] = j * GAP

    for i in range(1, m + 1):
        for j in range(1, n + 1):
            score = MATCH if seq1[i - 1] == seq2[j - 1] else MISMATCH
            dp[i][j] = max(
                dp[i - 1][j - 1] + score,
                dp[i - 1][j] + GAP,
                dp[i][j - 1] + GAP,
            )

    a1, a2 = [], []
    i, j = m, n
    while i > 0 or j > 0:
        if i > 0 and j > 0:
            score = MATCH if seq1[i - 1] == seq2[j - 1] else MISMATCH
            if dp[i][j] == dp[i - 1][j - 1] + score:
                a1.append(seq1[i - 1])
                a2.append(seq2[j - 1])
                i -= 1
                j -= 1
                continue
        if i > 0 and dp[i][j] == dp[i - 1][j] + GAP:
            a1.append(seq1[i - 1])
            a2.append("-")
            i -= 1
        else:
            a1.append("-")
            a2.append(seq2[j - 1])
            j -= 1

    return "".join(reversed(a1)), "".join(reversed(a2)), dp[m][n]


def p_distance(seq1, seq2):
    a1, a2, _ = align_pair(seq1, seq2)
    mismatches = sum(1 for x, y in zip(a1, a2) if x != y)
    return round(mismatches / max(len(a1), 1), 3)


def build_upgma_tree(labels, dist_matrix):
    clusters = {i: labels[i] for i in range(len(labels))}
    sizes = {i: 1 for i in range(len(labels))}
    d = {}
    for i in range(len(labels)):
        for j in range(i + 1, len(labels)):
            d[(i, j)] = dist_matrix[i][j]

    def get_d(a, b):
        return d[(min(a, b), max(a, b))]

    next_id = len(labels)
    while len(clusters) > 1:
        keys = sorted(clusters.keys())
        best_pair = None
        best_dist = float("inf")
        for idx_i in range(len(keys)):
            for idx_j in range(idx_i + 1, len(keys)):
                a, b = keys[idx_i], keys[idx_j]
                val = get_d(a, b)
                if val < best_dist:
                    best_dist = val
                    best_pair = (a, b)

        a, b = best_pair
        branch = round(best_dist / 2, 3)
        new_label = f"({clusters[a]}:{branch}, {clusters[b]}:{branch})"
        new_size = sizes[a] + sizes[b]

        for k in keys:
            if k not in (a, b):
                new_d = (get_d(a, k) * sizes[a] + get_d(b, k) * sizes[b]) / new_size
                d[(min(k, next_id), max(k, next_id))] = round(new_d, 3)

        del clusters[a], clusters[b]
        del sizes[a], sizes[b]
        clusters[next_id] = new_label
        sizes[next_id] = new_size
        next_id += 1

    return next(iter(clusters.values()))


def print_ascii_tree(newick_str):
    print("\n--- Evolutionary Tree (Newick) ---")
    print(newick_str + ";")
    print("\n--- Visual Branching View ---")
    indent = 0
    token = ""
    for ch in newick_str:
        if ch == "(":
            if token.strip():
                print("  " * indent + "├── " + token.strip())
                token = ""
            print("  " * indent + "└── (Node)")
            indent += 1
        elif ch == ",":
            if token.strip():
                print("  " * indent + "├── " + token.strip())
                token = ""
        elif ch == ")":
            if token.strip():
                print("  " * indent + "└── " + token.strip())
                token = ""
            indent = max(0, indent - 1)
        else:
            token += ch
    if token.strip():
        print("  " * indent + "└── " + token.strip())


def main():
    print("=== Sequence Alignment & Evolutionary Tree ===")
    sequences = {
        "Human": "ATGGCCATTGTAATGGGCCGCTGA",
        "Chimp": "ATGGCCATTGTAATGGGCCGCTGA",
        "Mouse": "ATGGCCATCGTCATGGGTCGCCGA",
        "Fish":  "ATGGCTATCGTACTAGGTCGTTAG",
    }

    labels = list(sequences.keys())
    print("\nSample Species Sequences:")
    for name, seq in sequences.items():
        print(f"  {name:6s}: {seq}")

    print("\n--- Pairwise Alignment (Human vs Mouse) ---")
    a1, a2, score = align_pair(sequences["Human"], sequences["Mouse"])
    match_line = "".join("|" if x == y else "." for x, y in zip(a1, a2))
    print(f"Human : {a1}")
    print(f"        {match_line}")
    print(f"Mouse : {a2}")
    print(f"Alignment Score: {score}")

    print("\n--- Distance Matrix (p-distance) ---")
    n = len(labels)
    matrix = [[0.0] * n for _ in range(n)]
    header = "        " + "".join(f"{name:>7s}" for name in labels)
    print(header)
    for i in range(n):
        row = f"{labels[i]:<8s}"
        for j in range(n):
            if i != j:
                matrix[i][j] = p_distance(sequences[labels[i]], sequences[labels[j]])
            row += f"{matrix[i][j]:7.3f}"
        print(row)

    tree = build_upgma_tree(labels, matrix)
    print_ascii_tree(tree)
    print("\n[Analysis complete]")


if __name__ == "__main__":
    main()
