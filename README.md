# CA Matrix Graph Explorer

**Vahid Dabbaghian**  
ITEM Group Inc., West Vancouver, British Columbia, Canada

An interactive research tool for exploring graphs built from finite-group cellular automata. Everything runs locally in the browser; no server, external dependencies, or API keys are required.

## Run

Open `index.html` in a browser. To serve it locally, run `python3 -m http.server 8000` from this directory and open `http://localhost:8000`.

## Features

- Generate a rank matrix from a finite group with either synchronous cyclic rule `(a,b,c) → abc⁻¹` (default) or `(a,b,c) → abc`, or import your own square rank matrix.
- Choose lexicographic or colexicographic enumeration for applicable group families.
- Construct the graph from row cycles or walks, or choose another edge rule.
- Explore symmetry and orbit layouts, degree rings, similarity circles (degree colours), rank-order circles, grids, and force-directed layouts.
- Inspect vertices, degrees, and incident edges; export SVG, PNG, and CSV files.

## Verify computations

Run `node test.cjs` (Node.js required for tests only). The tests check group axioms, CA evolution, graph construction, example edge counts, automorphisms, and circular layout behaviour.

## Host on GitHub Pages

After creating or selecting a repository, upload the contents of this directory to its default branch. For a public website, open the repository's **Settings → Pages**, use **Deploy from a branch**, and select the default branch and **/(root)**. GitHub Pages will display the published URL when the deployment succeeds. A private source repository can instead be used without enabling Pages. Choose the repository's visibility and licensing before sharing the source publicly.

The independent copy has no connection to the ChatGPT-hosted deployment, and is ready to run directly or host as static files.
