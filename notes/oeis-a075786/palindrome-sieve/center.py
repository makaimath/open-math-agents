"""Count admissible central halves modulo 11^5 for an even palindrome."""
from collections import Counter

for width in (3, 4, 5):
    counts = Counter()
    for n in range(10**width):
        half = str(n).zfill(width)
        middle = int(half + half[::-1])
        assert middle % 11 == 0
        counts[(middle // 11) % 11**4] += 1
    print(width, len(counts), max(counts.values()))
