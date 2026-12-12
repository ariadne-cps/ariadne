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
    neuro_symbolic["NEURO-<br/>SYMBOLIC"]
    neural_function["NEURAL<br/>FUNCTION"]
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
    reasoning --> neuro_symbolic

    sat --> bdd
    sat --> cdcl
    smt --> symbolic
    smt --> cdcl
    smt --> constraint_solving
    smt --> equation_solving

    evolution --> integration
    evolution --> system
    evolution --> expression_set
    evolution --> equation_solving
    evolution --> tree
    evolution --> drawing
    integration --> function
    integration --> logging
    system --> hybrid
    system --> neural_function
    neuro_symbolic --> neural_function
    neuro_symbolic --> expression_set
    neural_function --> ann
    neural_function --> function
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
- `reasoning` uses `evolution`, `smt`, `sat`, `paving`, `neuro-symbolic`.
- `evolution` uses `integration`, `system`, `expression-set`, `equation-solving`, `tree`, `drawing`.
- `system` uses `hybrid` and `neural-function`.
- `hybrid` uses `symbolic`; concrete hybrid sets and evolvers belong to `evolution`.
- `neuro-symbolic` uses `neural-function`, `expression-set`.
- `neural-function` uses `ann`, `function`; `ann` uses `threading`, `python-common`.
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

Dependencies are exposed transitively through C++ umbrella headers and composed Python modules. Reasoning reaches Symbolic through `evolution -> system -> hybrid -> symbolic`, `evolution -> expression-set -> symbolic`, `evolution -> drawing -> labelled -> symbolic`, `smt -> symbolic`, and `neuro-symbolic -> expression-set -> symbolic`. Neural Function is shared through System and Neuro-Symbolic; Expression Set is shared through Evolution and Neuro-Symbolic.

### Neural and symbolic ownership

- **ANN** owns neural-network architecture, parameter snapshots, native inference and training, and checkpoint serialization. It is independent of Function and Symbolic.
- **Neural Function** owns the mathematical Function representation of frozen neural networks, approximate and validated evaluation, and reusable layer and activation operations. Stored binary64 parameters have exact dyadic interpretations. `make_function(snapshot)` and `load_neural_function(...)` construct the neural Function without requiring symbolic expansion.
- **Symbolic** owns generic scalar and vector Function applications to expressions, their symbolic operations, and compilation to Function. The generic `apply` interface is independent of neural networks. Explicit formula expansion remains a distinct operation where supported.
- **Neuro-Symbolic** owns explicit neural-network expansion into expressions (`make_expression(snapshot, space)`) and specialist constrained and branched Taylor representations. It uses Neural Function for the shared numerical semantics and Expression Set for symbolic set representations.
- **System** owns dynamical-system declarations and compilation of their dynamics, auxiliary assignments, guards and resets. Neural feedback is expressed through ordinary Function applications and assignments.
- **Evolution** owns approximate and validated evolvers for ordinary and hybrid systems. It consumes the mathematical system interface and has no direct Neuro-Symbolic dependency. Numerical algorithms remain subject to their smoothness and validation contracts.
- **Reasoning** owns reachability and safety analysis, with SMT, SAT, paving and Neuro-Symbolic available through its dependency graph. Explicit neural expansion can be used to construct symbolic SMT inputs. Ariadne exposes the composed Reasoning API.

Each C++ type and Python binding has a single owning module. Higher-level modules expose dependency APIs without duplicating implementations or registrations.

## Commit consistency verification

The dependency graph is a directed acyclic graph (DAG). Each repository must use the same commit for any dependency reached through multiple direct submodules. The verification rules specify the required Gitlink consistency relationships. The module-specific lists below record the explicit CMake checks; these are not an automatic enumeration of the complete DAG. Auxiliary repositories are covered by separate rules.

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

**Example:** Reasoning checks Symbolic via `evolution -> system -> hybrid -> symbolic`, `evolution -> expression-set -> symbolic`, `evolution -> drawing -> labelled -> symbolic`, `smt -> symbolic`, and `neuro-symbolic -> expression-set -> symbolic`. All five paths must resolve to the same commit.

### `ariadne` commit constraints

- **Build**: `build`; `reasoning|build`.

### `reasoning` commit constraints

- **Build**: `build`; `evolution|build`; `smt|build`; `sat|build`; `paving|build`; `neuro-symbolic|build`.
- **EquationSolving**: `evolution|equation-solving`; `smt|equation-solving`.
- **Cdcl**: `smt|cdcl`; `sat|cdcl`.
- **Symbolic**: `evolution|system|hybrid|symbolic`; `evolution|expression-set|symbolic`; `evolution|drawing|labelled|symbolic`; `smt|symbolic`; `neuro-symbolic|expression-set|symbolic`.
- **ExpressionSet**: `evolution|expression-set`; `neuro-symbolic|expression-set`.
- **NeuralFunction**: `evolution|system|neural-function`; `neuro-symbolic|neural-function`.
- **Bdd**: `paving|bdd`; `sat|bdd`.
- **ConstraintSolving**: `evolution|expression-set|set|constraint-solving`; `smt|constraint-solving`.
- **Logging**: `evolution|integration|logging`; `benchmarking|logging`.

### `neuro-symbolic` commit constraints

- **Build**: `build`; `neural-function|build`; `expression-set|build`.
- **Function**: `neural-function|function`; `expression-set|symbolic|function`; `expression-set|set|constraint-solving|nonlinear-programming|function`.
- **PythonCommon**: `neural-function|ann|python-common`; `expression-set|symbolic|function|geometry|algebra|interval|numeric|foundation|python-common`.
- **Logging**: `neural-function|ann|threading|logging`; `expression-set|set|linear-programming|logging`; `expression-set|set|constraint-solving|nonlinear-programming|logging`.

### `evolution` commit constraints

- **Build**: `build`; `tree|build`; `integration|build`; `system|build`; `equation-solving|build`; `expression-set|build`.
- **Symbolic**: `system|hybrid|symbolic`; `expression-set|symbolic`; `drawing|labelled|symbolic`.
- **Function**: `integration|function`; `system|hybrid|symbolic|function`; `system|neural-function|function`; `expression-set|symbolic|function`; `equation-solving|function`.
- **Logging**: `tree|threading|logging`; `integration|logging`; `system|neural-function|ann|threading|logging`; `equation-solving|logging`; `benchmarking|logging`.

### `system` commit constraints

- **Build**: `build`; `hybrid|build`; `neural-function|build`.
- **Function**: `hybrid|symbolic|function`; `neural-function|function`.
- **PythonCommon**: `neural-function|ann|python-common`; `hybrid|symbolic|function|geometry|algebra|interval|numeric|foundation|python-common`.

### `neural-function` commit constraints

- **Build**: `build`; `ann|build`; `function|build`.
- **Utility**: `ann|threading|logging|utility`; `function|geometry|algebra|interval|numeric|foundation|utility`.
- **PythonCommon**: `ann|python-common`; `function|geometry|algebra|interval|numeric|foundation|python-common`.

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

- **Build**: `build`; `set|build`; `bdd|build`; `tree|build`.
- **Foundation**: `tree|foundation`; `set|linear-programming|algebra|interval|numeric|foundation`.
- **Threading**: `bdd|threading`; `tree|threading`.
- **Logging**: `set|linear-programming|logging`; `bdd|threading|logging`; `benchmarking|logging`.
- **PythonCommon**: `set|linear-programming|algebra|interval|numeric|foundation|python-common`; `bdd|python-common`.

### `set` commit constraints

- **Build**: `build`; `linear-programming|build`; `constraint-solving|build`.
- **Algebra**: `linear-programming|algebra`; `constraint-solving|nonlinear-programming|function|geometry|algebra`.
- **Logging**: `linear-programming|logging`; `constraint-solving|nonlinear-programming|logging`.

### `smt` commit constraints

- **Build**: `build`; `symbolic|build`; `cdcl|build`; `constraint-solving|build`; `equation-solving|build`.
- **Function**: `symbolic|function`; `constraint-solving|nonlinear-programming|function`; `equation-solving|function`.
- **Logging**: `cdcl|threading|logging`; `constraint-solving|nonlinear-programming|logging`; `equation-solving|logging`; `benchmarking|logging`.
- **PythonCommon**: `symbolic|function|geometry|algebra|interval|numeric|foundation|python-common`; `cdcl|python-common`.

### `sat` commit constraints

- **Build**: `build`; `bdd|build`; `cdcl|build`.
- **Threading**: `bdd|threading`; `cdcl|threading`.
- **PythonCommon**: `bdd|python-common`; `cdcl|python-common`.
- **Logging**: `bdd|threading|logging`; `benchmarking|logging`.

## Minimal checkout strategy

The CMake dependency machinery uses minimal submodule checkout for the repository being configured. When validating a dependency diamond, it descends into nested submodules only as far as needed to inspect and compare the referenced commits and verify that all paths resolve the same repository to the same commit.

**Each logical dependency is certified only once per CMake configuration run.** On the first successful `require_same_dependency_commit(NAME CHAINS ...)` call, CMake compares all the specified Gitlink commits and records a `GLOBAL` certification for `NAME`. Subsequent checks for the same logical repository in nested projects return immediately: they neither repeat the comparisons nor initialize submodules solely to follow those chains. Certification is recorded *only after* all paths agree; a mismatch still fails configuration. The property is keyed by the logical dependency name, **not by an individual Git commit SHA or checkout path**, and is reset for the next configuration run.

This relies on the repository invariant that each pinned submodule commit is already internally consistent. For example, once `paving` has certified `logging` across the paths `set -> linear-programming -> logging` and `bdd -> threading -> logging`, later nested checks for that same logical dependency can reuse the certification. This does not exempt the root's active `testing -> build` path or the relevant `benchmarking` paths from their required consistency checks, nor does it allow skipping an uncertified cross-branch comparison. Skipping a repeated consistency check does **not** suppress checkout of a submodule that must actually be configured or built.

Global certification relies on the completeness of the explicit paths at the first check. A higher-level check must cover any competing paths whose nested checks would subsequently be skipped, or rely on already established internal consistency of immutable pinned commits. Target deduplication (the `if(NOT TARGET ...)` guards in submodule configuration) prevents duplicate compilation, but does not compare Gitlinks. Successful compilation alone therefore does not establish commit convergence for paths omitted from the explicit checks.

Normal builds and commit-consistency checks use dependency-directed checkout to materialize the relevant repositories.

## Propagating changes upward

When a repository is modified and a repository above it must see those changes, the new dependency commit must be propagated upward along **every** path that reaches the consumer. Symbolic changes propagate through Hybrid, Expression Set, Labelled and SMT; Labelled reaches Evolution through Drawing. Expression Set changes converge through Evolution and Neuro-Symbolic at Reasoning. Neural Function changes propagate through System and Neuro-Symbolic, and ANN changes propagate through Neural Function. Reasoning supplies the converged functional dependencies to Ariadne.

This is necessary because a repository can be exposed through several branches of the graph. Updating only one branch would make different paths resolve the same dependency to different commits, which the CMake consistency check is expected to reject.

The special case is `build`: because every repository depends on it, making a new `build` commit visible at the top requires propagating that commit through the entire dependency graph, all the way to `ariadne`. This also includes maintaining consistency with the `build` commits pinned by the compilation root's `testing` and by any included `benchmarking`; `benchmarking` must additionally remain consistent on `logging` or, where appropriate, `utility`.
