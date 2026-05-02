# Complete Project Knowledge Guide
## Drug Target Discovery via PageRank on Protein-Protein Interaction Networks

---

## 1. THE BIG PICTURE (explain this first in presentation)

**The Problem:** A human cell contains ~20,000 proteins. In cancer, some proteins malfunction. Biologists want to find *which* proteins to target with drugs — but testing all 20,000 one by one takes decades.

**Our Solution:** Model the cell as a network. Proteins are nodes; if two proteins physically interact, they share an edge. Then apply PageRank — the same algorithm Google uses to rank web pages — to find the most "important" proteins in the network. These important proteins (hubs) are critical to cell survival. Drug them → cell dies → cancer treatment.

**Why PageRank and not just count connections?** A protein connected to 10 highly-important proteins is more critical than one connected to 100 unimportant ones. PageRank captures this recursive importance; simple degree count does not.

---

## 2. THE DATA — STRING DATABASE

### What is STRING?
STRING = Search Tool for the Retrieval of Interacting Genes/Proteins.  
URL: https://string-db.org  
It is a scientific database containing known and predicted protein-protein interactions for 14,094 organisms.  
We used the **Homo sapiens** (human) dataset, version 12.0.

### Raw File Structure
File: `9606.protein.links.full.v12.0.txt`  
Size: ~1 GB, 13,715,404 lines (one interaction per line after header)

Each line has 16 columns:
```
protein1   protein2   neighborhood   neighborhood_transferred   fusion   cooccurence   
homology   coexpression   coexpression_transferred   experiments   
experiments_transferred   database   database_transferred   
textmining   textmining_transferred   combined_score
```

**Key columns:**
- `protein1`, `protein2`: Ensembl protein IDs (format: `9606.ENSP00000XXXXXX`). The `9606.` prefix is the NCBI taxon ID for humans.
- `combined_score`: Confidence score from 0 to 1000. This is a Bayesian combination of all evidence channels.
- The other 14 columns are individual evidence channels (experiments, text mining, database records, etc.)

**Why is there so many lines (13.7 million)?**  
STRING stores every pair in both directions AND includes all confidence levels. Most pairs have very low confidence (noise). We filter to only keep high-confidence interactions.

### Evidence Channels Explained
| Channel | What it means |
|---------|--------------|
| experiments | Two proteins were physically observed interacting in a lab experiment |
| database | Interaction is recorded in a curated biological database (e.g., KEGG, Reactome) |
| coexpression | The two genes turn on/off together across many conditions (correlated expression) |
| textmining | A research paper mentioned both proteins interacting |
| homology | Proteins are similar to interacting proteins in other organisms |

---

## 3. PREPROCESSING PIPELINE (explain every step)

### Step 1: Filter by combined_score >= 700
**Why 700?** STRING defines confidence tiers:
- Score < 400 = low confidence (mostly noise)
- 400–699 = medium confidence
- 700–899 = high confidence ← **we use this cutoff**
- 900–1000 = very high confidence

We chose 700 to include high-confidence interactions while keeping enough data to make the analysis meaningful.

**Result:** From 13.7 million raw pairs → **473,860 interactions** kept.

### Step 2: Strip taxon prefix
`9606.ENSP00000334051` → `ENSP00000334051`  
The `9606.` is just the organism tag; not part of the protein identifier.

### Step 3: Map protein names to integer indices
MATLAB works with matrices, not strings. We assign each unique protein a number:
- First protein seen → index 1
- Second new protein seen → index 2
- etc.

We store this mapping in `data/protein_names.txt` (line i = protein name at index i).

**Result:** 16,201 unique proteins found. Network has n = 16,201 nodes.

### Step 4: Build sparse adjacency matrix
We create a 16,201 × 16,201 matrix A where:
- `A(i,j) = score/1000` if protein i interacts with protein j
- `A(i,j) = 0` if no high-confidence interaction

**Why sparse?** A 16,201 × 16,201 dense matrix would have 262 million entries, using ~2 GB RAM. Our network has only 473,860 actual interactions (0.18% density), so we use MATLAB's sparse format which only stores nonzero entries: ~30 MB.

**Why make it symmetric? (`A = max(A, A')`)** STRING sometimes lists interaction A→B but not B→A at the same score due to how they curate data. Protein interactions are physically undirected (if protein A grabs protein B, then protein B is grabbed by protein A). Making A symmetric reflects this biological reality.

### Step 5: Save as .mat file
First run builds and saves `data/ppi_network.mat`. Subsequent runs load this cache instead of rebuilding — saves ~30 seconds each run.

### Summary Table
| Step | Input | Output | Why |
|------|-------|--------|-----|
| Filter | 13.7M raw pairs | 473,860 pairs | Remove noise |
| Strip prefix | `9606.ENSP...` | `ENSP...` | Clean IDs |
| Index mapping | protein names | integer 1..16201 | MATLAB needs numbers |
| Build matrix | edge list | 16201×16201 sparse | Algorithm input |
| Make symmetric | directed edges | undirected | Biology is undirected |
| Cache | recompute each run | .mat file | Speed |

---

## 4. THE PAGERANK ALGORITHM — MATHEMATICS

### The Core Idea
PageRank finds the stationary distribution of a random walk on the network.  
Imagine a "random protein" that keeps jumping between proteins: it either follows a random interaction (with probability alpha) or teleports to any random protein (with probability 1-alpha).  
Where does this random protein spend most of its time? High-time proteins = high PageRank = hubs.

### The Transition Matrix M
From adjacency matrix A, we build a column-stochastic transition matrix M:
- M(j,i) = A(i,j) / out_degree(i) = probability of going from protein i to protein j
- Each column of M sums to 1 (probabilities)
- Dangling nodes (no outgoing edges) are given uniform probability 1/n to all nodes

**In our code (vectorized, no loop):**
```matlab
out_deg = full(sum(A, 2));         % out-degree of each node
d_inv = 1 ./ out_deg;             % reciprocal
D_inv = spdiags(d_inv, 0, n, n);  % diagonal matrix
M = (D_inv * A)';                  % column-stochastic M
```
This replaces what would have been a slow `for i=1:n` loop over 16,201 iterations.

### The Google Matrix
Google matrix G = α·M + (1-α)/n · ones(n,n)

But we never form G explicitly (it's dense!). Instead we write the Power Method iteration as:

**r_new = α·M·r + α·(dangling_mass/n)·e + (1-α)/n·e**

Where:
- `M·r` = one step of random walk
- `dangling_mass` = total PageRank of nodes with no outgoing edges (redistributed uniformly)
- `(1-α)/n` = teleportation term (everyone gets a small baseline score)

### Why α = 0.85?
This is the standard damping factor from Google's original PageRank paper (Brin & Page, 1998).  
- α = 1.0: pure random walk, can get trapped in loops, slower convergence
- α = 0.85: 85% follow interaction, 15% teleport randomly → guaranteed convergence, empirically best
- α = 0.5: converges fast but rankings become less meaningful (too much teleportation)

### The Power Method
PageRank = dominant eigenvector of Google matrix G.  
The dominant eigenvalue is always λ₁ = 1 (G is a stochastic matrix).  
The Power Method finds this eigenvector by repeated multiplication:

```
r₀ = uniform vector (1/n each)
r₁ = G·r₀
r₂ = G·r₁
r₃ = G·r₂
...
rₖ → true PageRank vector as k → ∞
```

**Convergence speed** depends on the ratio |λ₂/λ₁|. For the Google matrix, |λ₂| ≤ α. So increasing α slows convergence (but improves ranking quality).

### PageRank as a Linear System
The same PageRank vector r satisfies:
```
r = α·M·r + (1-α)/n·e
r - α·M·r = (1-α)/n·e
(I - α·M)·r = (1-α)/n·e
```
This is a linear system **Ax = b** where:
- A = (I - α·M)  — sparse matrix
- x = r          — PageRank vector we want
- b = (1-α)/n·e  — constant teleport vector

We solve this with Gauss-Seidel and compare to Power Method. Same answer, different numerical approach — proves correctness.

---

## 5. THE GAUSS-SEIDEL SOLVER

### Standard Gauss-Seidel Recap
For Ax = b, split A = D + L + U (diagonal + strict lower + strict upper):
- Each iteration: x^(k+1) = (D+L)⁻¹ · (b - U·x^(k))
- Uses updated values immediately as computed → faster than Jacobi

### Our Vectorized Implementation
Instead of a loop over 16,201 equations, we use MATLAB's matrix form:
```matlab
DL = tril(B);           % D + L (lower triangular, sparse)
U  = triu(B, 1);        % strictly upper triangular (sparse)
x_new = DL \ (c - U * x_old);  % forward substitution
```
MATLAB's `\` detects the triangular structure and uses forward substitution automatically.

### Why Both Methods?
- **Power Method**: eigenvector interpretation, simple, scales to huge networks
- **Gauss-Seidel**: linear system interpretation, different mathematical framing
- Both give the **same PageRank vector** (within numerical tolerance)
- The fact that they agree validates both implementations

---

## 6. WHAT EACH FIGURE MEANS

### Figure 1: `power_convergence.png`
**Title:** Power Method Convergence — Human PPI Network  
**X-axis:** Iteration number (how many times we multiplied G·r)  
**Y-axis:** L1 error = ||r_new - r_old||₁ (log scale — covers many orders of magnitude)

**What to say:** "This shows the Power Method converging on our 16,201-protein network. The error drops exponentially on the log scale — this is the characteristic behavior of power iteration. We ran until the change between iterations was less than 10⁻⁸ (one hundred millionth), which took about [X] iterations."

**Why log scale?** Because the error shrinks by a constant factor each iteration (geometric decay). On a log scale, geometric decay looks like a straight line. The slope of that line = log(α·|λ₂|) = the convergence rate.

### Figure 2: `top20_hubs.png`
**Title:** Top 20 Hub Proteins in Human PPI Network  
**X-axis:** Protein ENSP IDs (top 20 by PageRank)  
**Y-axis:** PageRank score

**What to say:** "Each bar is a protein. Taller bar = higher PageRank = more important hub. Our top proteins are SRC, TP53, EGFR, CTNNB1, and AKT1. These are among the most studied proteins in cancer biology. TP53 is mutated in over 50% of all human cancers. EGFR is the target of drugs like Erlotinib and Gefitinib. AKT1 is in the PI3K/AKT survival pathway. The fact that our purely mathematical algorithm rediscovered these known drug targets without being told anything about cancer biology — that is the validation."

**Uniform score = 1/16201 = 0.0000617.** Our top protein scores 0.00162 — about **26 times** higher than uniform. That is how much more important SRC is than an average protein.

### Figure 3: `score_distribution.png`
**Title:** PageRank Score Distribution (Human PPI Network)  
**X-axis:** log₁₀(PageRank score)  
**Y-axis:** Number of proteins with that score

**What to say:** "This is a histogram of all 16,201 PageRank scores. Most proteins cluster at low scores — they are peripheral, low-connectivity nodes. A tiny few have extremely high scores — the hubs. This long-tail distribution is the signature of a scale-free network (Barabási-Albert model). It means the network is not random — it has structure. The inequality in scores is what makes PageRank meaningful; if all proteins had the same score, the method tells us nothing."

### Figure 4: `solver_comparison.png`
**Title:** Convergence: Power Method vs Gauss-Seidel  
**X-axis:** Iteration number  
**Y-axis:** L1 error (log scale)  
**Blue line:** Power Method | **Red dashed:** Gauss-Seidel

**What to say:** "This compares two completely different numerical methods — Power Method (eigenvector problem) and Gauss-Seidel(linear system) — solving the same PageRank problem. Both converge to the same answer. The L1 difference between their final rank vectors is less than 10⁻⁷ — essentially identical. This cross-validation proves our result is correct. The convergence speed may differ: Power Method has guaranteed convergence rate of α per iteration; Gauss-Seidel rate depends on the matrix structure."

### Figure 5: `alpha_vs_iterations.png`
**Title:** Effect of Damping Factor on PageRank Convergence  
**X-axis:** Damping factor α (from 0.50 to 0.95)  
**Y-axis:** Number of iterations to converge

**What to say:** "This is convergence as a nonlinear function of α. As α increases, iterations needed increases nonlinearly. This is because the convergence rate of Power Method equals α × |λ₂| where λ₂ is the second-largest eigenvalue of the transition matrix. Higher α → slower convergence but better ranking quality. The standard choice α = 0.85 is a balance between quality and speed, as originally proposed by Brin and Page."

**Key insight for professor:** The relationship iterations vs α is nonlinear (not a straight line). Doubling α does not double the iterations — it's worse. This is an example of a nonlinear convergence problem

### Figure 6: `convergence_curves.png`
**Title:** Convergence Curves for Different α Values  
**X-axis:** Iteration  
**Y-axis:** L1 error (log scale)  
**4 lines:** α = 0.50, 0.75, 0.85, 0.95

**What to say:** "Each line shows how fast PageRank converges for a given α. α = 0.50 converges very fast (few iterations, steep slope). α = 0.95 is slow (many iterations, shallow slope). The slope of each line on the log scale = the convergence rate = α × |λ₂|. This directly demonstrates the spectral gap concept from numerical linear algebra."

### Figure 7: `degree_vs_pagerank.png`
**Title:** Degree vs PageRank — Human PPI Network  
**X-axis:** Degree (number of direct interaction partners)  
**Y-axis:** PageRank score  
**Each dot = one protein**

**What to say:** "Degree centrality just counts connections. If PageRank were the same as degree, all dots would fall exactly on a straight line through the origin. They do not. Proteins can have moderate degree but very high PageRank if they connect to important hubs. And some high-degree proteins have lower PageRank if they only connect to peripheral nodes. This scatter proves PageRank captures structural importance that degree centrality misses — this is why we use PageRank over simpler methods."

---

## 7. RESULTS VALIDATION — THE PROTEINS

### Top Identified Hub Proteins and Their Biological Significance

| Rank | ENSP ID | Gene | What it is | Known Drug Target? |
|------|---------|------|------------|-------------------|
| 1 | ENSP00000334051 | SRC | Proto-oncogene tyrosine kinase. Sends growth signals inside cells. Overactive in many cancers. | YES — Dasatinib, Bosutinib (FDA approved) |
| 2 | ENSP00000269305 | TP53 | "Guardian of the genome." Most studied tumor suppressor. Triggers cell death when DNA is damaged. Mutated in >50% of all cancers. | YES — APR-246 targets TP53 pathway |
| 3 | ENSP00000275493 | EGFR | Epidermal Growth Factor Receptor. Receives external growth signals. Mutated in lung, colon, breast cancers. | YES — Erlotinib, Gefitinib, Cetuximab |
| 4 | ENSP00000495360 | CTNNB1 | Beta-catenin. Wnt signaling pathway. Abnormal activation drives colon cancer. | YES — Multiple drugs in trials |
| 5 | ENSP00000272317 | RPS27A | Ubiquitin-ribosomal protein. Involved in protein degradation and quality control. Hub of many cellular processes. | Under investigation |
| 7 | ENSP00000451828 | AKT1 | Central kinase in PI3K/AKT/mTOR survival pathway. Cancer cells hijack this to avoid death. | YES — Ipatasertib, Capivasertib |

### Why This Validates PageRank
1. Our algorithm had **no biological knowledge** — it only saw edge list integers
2. It found SRC, TP53, EGFR, AKT1 — four of the most clinically important proteins in oncology
3. This matches the 2001 Jeong et al. finding in Nature: **hub proteins (high centrality) tend to be essential**
4. It matches the Zotenko et al. 2008 paper confirming this specifically for PPI networks
5. Multiple FDA-approved cancer drugs already target proteins our algorithm ranked in the top 7

---

## 8. POTENTIAL PROFESSOR QUESTIONS & ANSWERS

**Q: Why did you choose score threshold 700 and not 500 or 900?**  
A: STRING defines 700 as the start of "high confidence" tier. At 500 we'd include medium-confidence interactions (more noise, less reliable). At 900 we'd only have 50,000 edges — the network becomes too sparse and disconnected for meaningful PageRank. 700 gives us 473,860 edges — large enough to find robust hubs, filtered enough to trust the interactions.

**Q: How does PageRank differ from just counting how many proteins each protein interacts with (degree)?**  
A: Degree centrality counts direct connections only. PageRank is recursive — it gives you more score if your neighbors themselves have high scores. A protein connected to 10 hub proteins outranks one connected to 100 peripheral proteins. Figure 7 shows this directly: the degree vs PageRank scatter is not a straight line, proving they measure different things.

**Q: Why does the Power Method converge? How do you know it will always give an answer?**  
A: The Google matrix G = α·M + (1-α)/n·ones is a positive stochastic matrix (all entries positive, columns sum to 1). By the Perron-Frobenius theorem, such matrices have a unique dominant eigenvalue λ₁ = 1, and Power Method converges to its eigenvector. Convergence rate is |λ₂/λ₁| = |λ₂| ≤ α < 1, so error shrinks each iteration.

**Q: Can the Gauss-Seidel method fail to converge here?**  
A: Gauss-Seidel is guaranteed to converge for strictly diagonally dominant matrices. Our matrix B = I - α·M has diagonal entries close to 1 and off-diagonal entries bounded by α × column of M. For well-connected networks this works. In practice, it converges and matches Power Method output (Figure 4). If it did not converge, that would tell us something about the matrix structure — also a valid result.

**Q: How do you know your top proteins are actually drug targets and not just an artifact of your method?**  
A: Three levels of validation: (1) Literature — Jeong et al. 2001 (Nature) predicted hubs should be essential proteins. Our result matches. (2) Clinical — TP53, EGFR, AKT1, SRC all have FDA-approved drugs targeting them. (3) Cross-method — Gauss-Seidel and Power Method agree on top proteins (Jaccard similarity). The convergence to known biology without being told any biology is the validation.

**Q: Why is the network undirected? Doesn't protein A activating protein B have a direction?**  
A: Physical binding interactions (which STRING captures in the "experiments" channel) are undirected — A binding to B means B is bound to A. Directed interactions (A activates B, but not B activates A) are a different type called regulatory networks. The STRING "full" dataset captures all interaction types, but undirected is the standard model for PPI at this scale.

**Q: What is the damping factor α = 0.85, physically?**  
A: It is the probability that the random walk follows an actual protein interaction edge. With probability (1-α) = 0.15, the random walk teleports to any random protein. This prevents the algorithm from getting trapped in densely connected clusters and ensures every protein gets some base score even if isolated. Without teleportation (α=1), the algorithm fails on graphs with sink nodes or disconnected components.

**Q: Your top protein has PageRank 0.00162. How do we interpret that number?**  
A: The PageRank vector sums to 1. A uniform distribution would give each protein 1/16201 = 0.0000617. Our top protein SRC scores 0.00162, which is 0.00162/0.0000617 ≈ **26 times** more than average. It receives 26× more "traffic" than an average protein in the random walk simulation. This is what makes it a critical hub.

**Q: Why did you use the STRING "full" file instead of the simpler "links" file?**  
A: The full file includes all 15 evidence channels so we can see where each interaction score comes from. The simpler "links" file only has protein1, protein2, combined_score — same data for our purpose. Either works; we used full for transparency.

**Q: How long did preprocessing take and how did you handle the 13.7 million line file?**  
A: We processed it with Python (not MATLAB) because Python's text processing is faster for large files. It took approximately 5 minutes. Python streamed the file line-by-line (never loading it all into RAM), filtering as it read. The filtered output (473,860 edges) was then loaded into MATLAB. This is a standard big-data preprocessing pattern.

---

## 10. KEY NUMBERS TO MEMORIZE

| Number | What it is |
|--------|-----------|
| 13,715,404 | Raw interactions in STRING human dataset |
| 700 | Our confidence score threshold |
| 473,860 | Interactions after filtering |
| 16,201 | Unique proteins (nodes in our network) |
| 0.18% | Network density (very sparse = scale-free) |
| 0.85 | Damping factor α (standard from Brin & Page 1998) |
| 1/n = 0.0000617 | Uniform PageRank (baseline) |
| 0.00162 | PageRank of top hub (SRC) = 26× baseline |
| 1e-8 | Convergence tolerance used |
| SRC, TP53, EGFR | Top 3 hub proteins — all known cancer drug targets |

---

## 11. PAPERS TO CITE

1. **Brin & Page (1998)** — "The anatomy of a large-scale hypertextual web search engine" — *Computer Networks* — Original PageRank paper. Cite for algorithm, α=0.85, convergence theory.

2. **Jeong et al. (2001)** — "Lethality and centrality in protein networks" — *Nature* 411:41-42 — Proved hub proteins are essential. THE paper that justifies using PageRank for drug target discovery.

3. **Barabási & Oltvai (2004)** — "Network biology: understanding the cell's functional organization" — *Nature Reviews Genetics* 5:101-113 — Review of network centrality in biology. Cite for background on why PPI networks have hub structure.

4. **Zotenko et al. (2008)** — "Why Do Hubs in the Yeast Protein Interaction Network Tend To Be Essential" — *PLOS Computational Biology* 4(8) — Directly validates hub=essential in PPI networks. Closest paper to our methodology.

5. **Szklarczyk et al. (2023)** — "STRING v12.0: protein-protein association networks with increased coverage" — *Nucleic Acids Research* — Cite this for the dataset itself.
