# Supplementary information not included in report
## 2. Merging the two callers (`src/03_merge_sv.py`)
### 2.1
**Reading Manta's bracket notation.** A BND ALT such as `N[chr2:100[` says where the partner is (chr2:100) and, through the brackets, which ends are joined:
- bracket *after* the base (`N[...[`, `N]...]`): our 3′ end (the DNA to the left of our breakpoint) is joined; bracket *before* the base: our 5′ end;
- `[` means the partner's 5′ end (the DNA to the right of the partner breakpoint) is joined, `]` means its 3′ end.

So `N[chr2:100[` is `3to5`, `N]chr2:100]` is `3to3`, `]chr2:100]N` is `5to3` and `[chr2:100[N` is `5to5`. This is the same code Delly uses in its `CT` tag, so the two callers can be compared.

### 2.2 The `FLIP` table

```python
FLIP = {"3to5": "5to3", "5to3": "3to5", "3to3": "3to3", "5to5": "5to5", "NtoN": "NtoN"}
```

FLIP fixes the orientation label when the code swaps the order of an SV's two breakpoints.

**What the label means.** Each SV is a junction joining two breakpoints. The orientation label (Delly's `CT` tag, written `XtoY`) says which end of each side is glued:
- **X** is the end used at breakpoint 1, **Y** the end used at breakpoint 2;
- **3** means the DNA *to the left* of the breakpoint (its 3′ end), **5** means the DNA *to the right* (its 5′ end).

Take a deletion between chr1:100 and chr1:500:

```
before:  ======A======|100 ~~~~deleted~~~~ 500|======B======
after:   ======A======|======B======
```

The left part (A) ends at 100, so its **3′** end is used. The right part (B) starts at 500, so its **5′** end is used. Read from 100 to 500, the label is **3to5**.

**Why it flips.** Read the same junction starting from 500: first B's **5′** end, then A's **3′** end. The label becomes **5to3**. Nothing in the DNA changed; only the reading direction did. So when breakpoints 1 and 2 are swapped, the two numbers swap too:

| Label | After swapping breakpoints | Why |
|---|---|---|
| 3to5 | 5to3 | the two ends are different, so the order matters |
| 5to3 | 3to5 | same |
| 3to3 | 3to3 | both ends are the same, so swapping changes nothing (an inversion-type junction) |
| 5to5 | 5to5 | same |
| NtoN | NtoN | orientation unknown (insertions) |

Manta and Delly can describe the same translocation from opposite ends. For the chr8–chr12 event, one caller's record might sit on chr12 and point to chr8, while the other starts on chr8. To compare them, `to_event()` always puts the lower breakpoint first (in the reference's chromosome order, taken from the `##contig` lines):

```python
if (rank[c2], p2) < (rank[c1], p1):  # put the lower breakpoint first
    c1, p1, c2, p2, ct = c2, p2, c1, p1, FLIP[ct]
```

After that, both callers describe the event in the same direction, so `same_event()` can compare positions and labels directly. Without FLIP, the positions would line up but the labels would read `3to5` vs `5to3`, and the match would be missed.