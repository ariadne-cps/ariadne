# Structure

## Dependency architecture

This document defines Ariadne's functional dependency architecture, C++/Python ownership boundaries, and dependency commit-consistency requirements. Its graph and rules describe the repository structure.

Arrows point from a consumer to a dependency. The graph is transitively reduced: it shows a minimal set of functional edges preserving reachability, rather than every direct CMake or Git submodule declaration. The auxiliary `build`, `testing`, and `benchmarking` repositories are addressed in the consistency rules below.

```mermaid
%%{init: {"flowchart": {"nodeSpacing": 8, "rankSpacing": 90, "padding": 10}}}%%
flowchart TD
    classDef default font-size:20px;
    ariadne["ARIADNE"]
    reasoning["REASONING"]
    sat["SAT"]
    smt["SMT"]
    neural_set["NEURAL<br/>SET"]
    evolution["EVOLUTION"]
    integration["INTEGRATION"]
    system["SYSTEM"]
    hybrid["HYBRID"]
    labelled["LABELLED"]
    drawing["DRAWING"]
    expression_set["EXPRESSION<br/>SET"]
    paving["PAVING"]
    tree["TREE"]
    set["SET"]
    ann["ANN"]
    symbolic["SYMBOLIC"]
    constraint_solving["CONSTRAINT<br/>SOLVING"]
    equation_solving["EQUATION<br/>SOLVING"]
    nonlinear_programming["NONLINEAR<br/>PROGRAMMING"]
    linear_programming["LINEAR<br/>PROGRAMMING"]
    function["FUNCTION"]
    geometry["GEOMETRY"]
    algebra["ALGEBRA"]
    interval["INTERVAL"]
    numeric["NUMERIC"]
    rendering["RENDERING"]
    bdd["BDD"]
    cdcl["CDCL"]
    threading["THREADING"]
    logging["LOGGING"]
    foundation["FOUNDATION"]
    utility["UTILITY"]
    python_common["PYTHON<br/>COMMON"]

    ariadne --> reasoning
    reasoning --> evolution
    reasoning --> sat
    reasoning --> smt
    reasoning --> paving

    sat --> bdd
    sat --> cdcl
    smt --> symbolic
    smt --> cdcl
    smt --> constraint_solving
    smt --> equation_solving

    evolution --> integration
    evolution --> system
    evolution --> neural_set
    evolution --> expression_set
    evolution --> equation_solving
    evolution --> tree
    evolution --> drawing
    integration --> function
    integration --> logging
    system --> hybrid
    system --> ann
    neural_set --> ann
    neural_set --> set
    ann --> threading
    ann --> python_common

    drawing --> labelled
    drawing --> set
    drawing --> rendering
    drawing --> threading
    labelled --> symbolic
    hybrid --> symbolic
    expression_set --> symbolic
    expression_set --> set

    paving --> set
    paving --> bdd
    paving --> tree
    tree --> foundation
    tree --> threading
    set --> linear_programming
    set --> constraint_solving

    symbolic --> function
    constraint_solving --> nonlinear_programming
    equation_solving --> function
    equation_solving --> logging
    nonlinear_programming --> function
    nonlinear_programming --> logging
    linear_programming --> algebra
    linear_programming --> logging
    function --> geometry
    geometry --> algebra
    algebra --> interval
    interval --> numeric
    numeric --> foundation

    rendering --> utility
    rendering --> python_common
    bdd --> threading
    bdd --> python_common
    cdcl --> threading
    cdcl --> python_common
    threading --> logging
    logging --> utility
    foundation --> utility
    foundation --> python_common
```

The list and diagram define a *transitively reduced* functional dependency graph. Every displayed edge denotes an essential reachability relationship. Python types are registered in the same module that owns their C++ definitions.

- `ariadne` uses `reasoning`.
- `reasoning` uses `evolution`, `smt`, `sat`, `paving`.
- `evolution` uses `integration`, `system`, `neural-set`, `expression-set`, `equation-solving`, `tree`, `drawing`.
- `system` uses `hybrid` and `ann`.
- `hybrid` uses `symbolic`; concrete hybrid sets and evolvers belong to `evolution`.
- `neural-set` uses `ann`, `set`; `ann` uses `threading`, `python-common`.
- `expression-set` uses `symbolic`, `set`; symbolic variable-domain types and Python bindings belong to `symbolic`.
- `integration` uses `function`, `logging`.
- `drawing` uses `labelled`, `set`, `rendering`, `threading`; `labelled` uses `symbolic` in the reduced graph.
- `paving` uses `set`, `bdd`, `tree`; `tree` uses `foundation`, `threading`.
- `set` uses `linear-programming`, `constraint-solving`.
- `smt` uses `symbolic`, `constraint-solving`, `equation-solving`, `cdcl`; `sat` uses `bdd`, `cdcl`.
- `symbolic` uses `function`; `constraint-solving` uses `nonlinear-programming`.
- `equation-solving` uses `function`, `logging`; `nonlinear-programming` uses `function`, `logging`.
- `linear-programming` uses `algebra`, `logging`.
- `function` uses `geometry`; `geometry` uses `algebra`; `algebra` uses `interval`; `interval` uses `numeric`; `numeric` uses `foundation`.
- `rendering` uses `utility`, `python-common`; `bdd` and `cdcl` use `threading`, `python-common`.
- `threading` uses `logging`; `logging` uses `utility`; `foundation` uses `utility`, `python-common`.

`python-common` is a leaf of the functional graph. Every repository also uses `build`; its commit requirements are specified below.

`testing` uses `build`. The root repository's active `testing` submodule supplies the test infrastructure for a compilation. Its `build` commit must match the other `build` commits used by that compilation. Individual `testing` Gitlinks can evolve independently.

Repositories with benchmarks use `benchmarking`, whose dependencies are `logging`, `build`, and `testing`. The corresponding consistency obligations are specified below.

Dependencies are exposed transitively. Reasoning reaches Symbolic through `evolution -> system -> hybrid -> symbolic`, `evolution -> expression-set -> symbolic`, and `smt -> symbolic`. Evolution has direct dependencies on System, Neural Set, and Expression Set.

## Commit consistency verification

The dependency graph is a directed acyclic graph (DAG). Each repository must use the same commit for any dependency reached through multiple direct submodules. The checks below specify the required Gitlink consistency relationships and their CMake paths. Auxiliary repositories are covered by separate rules.

### Verification rules

1. For each repository, consider every dependency reachable through two or more of its direct submodules. Only such shared dependencies can require a local cross-submodule commit comparison.
2. Compare commit identities (not merely repository names, branches, or version labels). A successful equality check on a dependency also fixes the commits of all its transitive dependencies, provided that the dependency's commit identifies an immutable, consistent submodule structure.
3. Perform the checks in dependency order: check an upstream/shared repository before using its equality to infer equality for repositories farther downstream. The local consistency of each submodule must also have been established before these inferences are used.
4. After checking a shared dependency, treat the direct submodules synchronized by that comparison as one equivalence group **for descendants of that shared dependency**. This does not assert that their unrelated dependencies match.
5. For a later shared dependency, compare just **one representative path from each still-distinct group** that reaches it. Choose the shortest path from any direct submodule in each group; if several paths are equally short, any one is sufficient.
6. Omit a downstream check if all direct submodules reaching that dependency already belong to one synchronized group. Do not omit a check that is still needed to connect another, previously unverified group.
7. `build`, which every repository uses but which is omitted from the graph, must be checked separately. In particular, the comparison must include `testing -> build` for the active `testing` submodule of the compilation root and, wherever `benchmarking` is included, `benchmarking -> build`, alongside all other paths to `build`.
8. No consistency check between distinct **`testing` commits** is required: only the compilation root's `testing` is used. This exemption does not apply to its `build` dependency, which must pass rule 7.
9. Wherever `benchmarking` is included, its `logging` dependency also requires consistency: add `benchmarking -> logging` to the `logging` constraint if the root repository uses `logging`; otherwise add `benchmarking -> logging -> utility` to the `utility` constraint, since the root necessarily uses `utility`. These comparisons are in addition to the functional graph-derived constraints.

The checks below use paths from direct submodules. The auxiliary rules 7 and 9 apply. All paths listed within a shared dependency check must resolve to one commit.

**Example:** Reasoning checks Symbolic via `evolution -> system -> hybrid -> symbolic`, `evolution -> expression-set -> symbolic`, and `smt -> symbolic`. All three paths must resolve to the same commit.

### `reasoning` commit constraints

The `reasoning/CMakeLists.txt` checks are:

- **Build**: `build`; `evolution|build`; `smt|build`; `sat|build`; `paving|build`.
- **EquationSolving**: `evolution|equation-solving`; `smt|equation-solving`.
- **Cdcl**: `smt|cdcl`; `sat|cdcl`.
- **Symbolic**: `evolution|system|hybrid|symbolic`; `evolution|expression-set|symbolic`; `smt|symbolic`.
- **Bdd**: `paving|bdd`; `sat|bdd`.
- **ConstraintSolving**: `evolution|expression-set|set|constraint-solving`; `smt|constraint-solving`.
- **Logging**: `evolution|integration|logging`; `benchmarking|logging`.

### `neural-set` commit constraints

- **`logging`**:
  - `ann -> threading -> logging`
  - `set -> linear-programming -> logging`
- **`python-common`**:
  - `ann -> python-common`
  - `set -> linear-programming -> algebra -> interval -> numeric -> foundation -> python-common`

### `evolution` commit constraints

The `evolution/CMakeLists.txt` checks are:

- **Build**: `build`; `tree|build`; `integration|build`; `system|build`; `neural-set|build`; `expression-set|build`; `equation-solving|build`; `drawing|build`.
- **Function**: `integration|function`; `system|hybrid|symbolic|function`; `expression-set|symbolic|function`; `equation-solving|function`.
- **Logging**: `tree|threading|logging`; `integration|logging`; `neural-set|ann|threading|logging`; `equation-solving|logging`; `benchmarking|logging`.
- **Set**: `drawing|set`; `expression-set|set`; `neural-set|set`.
- **Ann**: `neural-set|ann`; `system|ann`.
- **Threading**: `drawing|threading`; `neural-set|ann|threading`; `system|ann|threading`.

### `system` commit constraints

The `system/CMakeLists.txt` checks are:

- **Build**: `build`; `hybrid|build`; `ann|build`.

These checks are combined with the general shared-dependency verification rules.

### `labelled` commit constraints

The `labelled/CMakeLists.txt` checks are:

- **Build**: `build`; `symbolic|build`; `function|build`; `utility|build`.
- **Function**: `function`; `symbolic|function`.

### `drawing` commit constraints

The `drawing/CMakeLists.txt` checks are:

- **Build**: `build`; `set|build`; `rendering|build`; `threading|build`; `labelled|build`.
- **Function**: `labelled|symbolic|function`; `set|constraint-solving|nonlinear-programming|function`.
- **Utility**: `rendering|utility`; `set|linear-programming|logging|utility`; `labelled|utility`.
- **Logging**: `set|linear-programming|logging`; `threading|logging`.
- **PythonCommon**: `rendering|python-common`; `set|linear-programming|algebra|interval|numeric|foundation|python-common`.

### `expression-set` commit constraints

The `expression-set/CMakeLists.txt` checks are:

- **Build**: `build`; `set|build`; `symbolic|build`.
- **Function**: `symbolic|function`; `set|constraint-solving|nonlinear-programming|function`.

### `paving` commit constraints

- **`foundation`**:
  - `set -> linear-programming -> algebra -> interval -> numeric -> foundation`
  - `tree -> foundation`
- **`threading`**:
  - `bdd -> threading`
  - `tree -> threading`
- **`logging`**:
  - `set -> linear-programming -> logging`
  - `bdd -> threading -> logging`
- **`python-common`**:
  - `tree -> foundation -> python-common`
  - `bdd -> python-common`

### `set` commit constraints

- **`algebra`**:
  - `linear-programming -> algebra`
  - `constraint-solving -> nonlinear-programming -> function -> geometry -> algebra`
- **`logging`**:
  - `linear-programming -> logging`
  - `constraint-solving -> nonlinear-programming -> logging`

### `smt` commit constraints

- **`function`**:
  - `symbolic -> function`
  - `constraint-solving -> nonlinear-programming -> function`
  - `equation-solving -> function`
- **`logging`**:
  - `constraint-solving -> nonlinear-programming -> logging`
  - `equation-solving -> logging`
  - `cdcl -> threading -> logging`
- **`python-common`**:
  - `symbolic -> function -> geometry -> algebra -> interval -> numeric -> foundation -> python-common`
  - `cdcl -> python-common`
### `sat` commit constraints

- **`threading`**:
  - `bdd -> threading`
  - `cdcl -> threading`
- **`python-common`**:
  - `bdd -> python-common`
  - `cdcl -> python-common`

## Minimal checkout strategy

The CMake dependency machinery uses minimal submodule checkout for the repository being configured. When validating a dependency diamond, it descends into nested submodules only as far as needed to inspect and compare the referenced commits and verify that all paths resolve the same repository to the same commit.

**Each logical dependency is certified only once per CMake configuration run.** On the first successful `require_same_dependency_commit(NAME CHAINS ...)` call, CMake compares all the specified Gitlink commits and records a `GLOBAL` certification for `NAME`. Subsequent checks for the same logical repository in nested projects return immediately: they neither repeat the comparisons nor initialize submodules solely to follow those chains. Certification is recorded *only after* all paths agree; a mismatch still fails configuration. The property is keyed by the logical dependency name, **not by an individual Git commit SHA or checkout path**, and is reset for the next configuration run.

This relies on the repository invariant that each pinned submodule commit is already internally consistent. For example, once `paving` has certified `logging` across the paths `set -> linear-programming -> logging` and `bdd -> threading -> logging`, later nested checks for that same logical dependency can reuse the certification. This does not exempt the root's active `testing -> build` path or the relevant `benchmarking` paths from their required consistency checks, nor does it allow skipping an uncertified cross-branch comparison. Skipping a repeated consistency check does **not** suppress checkout of a submodule that must actually be configured or built.

Normal builds and commit-consistency checks use dependency-directed checkout to materialize the relevant repositories.

## Propagating changes upward

When a repository is modified and a repository above it must see those changes, the new dependency commit must be propagated upward along **every** path that reaches the consumer. Symbolic changes converge through Hybrid, Expression Set and SMT; ANN changes converge through System and Neural Set in Evolution.

This is necessary because a repository can be exposed through several branches of the graph. Updating only one branch would make different paths resolve the same dependency to different commits, which the CMake consistency check is expected to reject.

The special case is `build`: because every repository depends on it, making a new `build` commit visible at the top requires propagating that commit through the entire dependency graph, all the way to `ariadne`. This also includes maintaining consistency with the `build` commits pinned by the compilation root's `testing` and by any included `benchmarking`; `benchmarking` must additionally remain consistent on `logging` or, where appropriate, `utility`.
