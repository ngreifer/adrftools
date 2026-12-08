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
mocked_namespaces <- c("adrftools", "rlang", "insight")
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

  list(options = options()[start_options],
       envvars = as.list(Sys.getenv()),
       wd = getwd(),
       libpaths = .libPaths(),
       sequential_plan = !isNamespaceLoaded("future") ||
         inherits(future::plan(), "sequential"),
       functions = fns)
})
