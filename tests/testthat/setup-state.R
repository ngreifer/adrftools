# Reports any test that leaves global state changed behind it, so that a test
# cannot pass alone and then change the results of the files run after it. The
# state compared is what these tests could change: options, environment
# variables, the working directory, the library paths, the future plan, and the
# functions of the namespaces whose bindings tests mock. A mock or an on.exit()
# inside a patrick::with_parameters_test_that() case is never removed or run,
# which is how a mock of `.hat_values()` once gave every later file the HC1
# fallback and a multisession plan once sent every later file to workers.
#
# Packages add options of their own when they are loaded or first used (e.g.,
# `future.globals.maxSize`, or `marginaleffects_model_classes` on the first call
# to marginaleffects), so only the options that existed when the suite started
# are compared; a test that adds a new option is not caught.
#
# The mocked namespaces are loaded here so that loading one on its first use
# (e.g., insight, when the package is installed rather than loaded with
# load_all()) is not reported as a change. Some libraries set environment
# variables of their own when they are first loaded, which no test controls,
# so these are not compared: `__KMP_REGISTERED_LIB_<pid>`, set by the OpenMP
# runtime, and `PROCESSX_NOTIFY_OLD_SIGCHLD`, set by processx (e.g., when a
# Bayesian model is fit).
mocked_namespaces <- c("adrftools", "rlang", "insight")
invisible(lapply(mocked_namespaces, loadNamespace))

start_options <- names(options())

testthat::set_state_inspector(function() {
  fns <- lapply(mocked_namespaces, function(pkg) {
    if (!isNamespaceLoaded(pkg)) {
      return(NULL)
    }

    ns <- as.list(asNamespace(pkg), all.names = TRUE, sorted = TRUE)

    rlang::hash(Filter(is.function, ns))
  })
  names(fns) <- mocked_namespaces

  envvars <- as.list(Sys.getenv())
  envvars <- envvars[!startsWith(names(envvars), "__KMP_REGISTERED_LIB_") &
                       names(envvars) != "PROCESSX_NOTIFY_OLD_SIGCHLD"]

  list(options = options()[start_options],
       envvars = envvars,
       wd = getwd(),
       libpaths = .libPaths(),
       sequential_plan = !isNamespaceLoaded("future") ||
         inherits(future::plan(), "sequential"),
       functions = fns)
})
