# Run from the project root after installing the frozen longanon 0.5.0 archive.
# Synthetic execution demonstration, not comparative validation or deployment.
validated_library <- "tools/vendor/validated-library"
withr::with_libpaths(if (dir.exists(validated_library)) validated_library else character(), {
  library(longanon)
  stopifnot(as.character(packageVersion("longanon")) == "0.5.0")
  withr::with_seed(20261117, { # Public synthetic demo only; never publish real-release RNG state.
    n <- 24L
    grid <- 0:7
    ids <- rep(seq_len(n), each=length(grid))
    time <- rep(grid, n)
    regular <- la_data(data.frame(id=ids, time=time,
      value=sin(time/2)+rep(rnorm(n, sd=.1), each=length(grid))+rnorm(n*length(grid), sd=.05)))
    panel <- la_panel(data.frame(id=ids, time=time,
      a=regular$data$value, b=cos(time/2)+rnorm(n*length(grid), sd=.05)), c("a", "b"))

    # A conservative shared declaration account; three releases, epsilon .3 each.
    # This private process-local object is not attached to any output.
    session <- release_session(epsilon_limit=.99, delta_limit=4e-6)
    regular_mean <- session_release(session, "dp_mean_curve", regular,
      list(epsilon=.3, delta=1e-6, bound=5, components=3, public_n=n, grid=grid))
    panel_mean <- session_release(session, "dp_mean_panel", panel,
      list(epsilon=.3, delta=1e-6, bound=5, components=3, public_n=n, grid=grid,
        scales=c(a=1, b=1)))

    # Everyone is observed at both public endpoints: no hidden extrapolation.
    parts <- lapply(seq_len(n), function(id) {
      t <- c(0, c(.3, .9, 1.6)+runif(3, -.03, .03), 2)
      data.frame(id=id, time=t, value=sin(t)+rnorm(1, sd=.1)+rnorm(5, sd=.05))
    })
    irregular <- la_data(do.call(rbind, parts), "irregular")
    spec <- functional_spec(c(0, 2), n_basis=6, lambda=.05)
    output_grid <- seq(0, 2, length.out=9)
    irregular_mean <- session_release(session, "dp_functional_mean", irregular,
      list(spec=spec, grid=output_grid, epsilon=.3, delta=1e-6, bound=5, public_n=n))

    # Separate unprotected model synthesis: no privacy or predictive-gain claim.
    synthetic_curves <- synthesize_functional(irregular, spec, output_grid,
      n=12, shrinkage=.1)

    events <- data.frame(id=rep(seq_len(n), each=3), time=rep(c(1, 3, 5), n),
      value=rep(c("admission", "therapy", "discharge"), n))
    events$value[3] <- "rare_event"
    events <- la_data(events, "events")
    sensitive <- setNames(rep(c("group_a", "group_b"), length.out=n), seq_len(n))
    problem <- event_problem(events, sensitive, time_width=1)
    protected_patterns <- anonymize_event_patterns(problem, k=3, L=2, beta=.5,
      reference=c(group_a=.5, group_b=.5), max_patterns=10000)

    # Execution checks only: these are not quality or security certification.
    stopifnot(regular_mean$output_unit == "aggregate",
      panel_mean$output_unit == "aggregate", irregular_mean$output_unit == "aggregate",
      isTRUE(protected_patterns$verification$complete),
      isTRUE(protected_patterns$verification$passed),
      length(unique(synthetic_curves$data$id)) == 12)
    cat("Selected-method demonstration completed on synthetic data.\n")
    cat("Core: regular DP mean; joint panel DP mean; functional DP mean; bounded event-pattern release.\n")
    cat("Optional synthesis: unprotected shrinkage-Gaussian functional draws.\n")
    cat("No new method benchmark, augmentation benefit or deployment certification claimed.\n")
  })
}, action = "prefix")
