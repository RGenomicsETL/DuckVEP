if (requireNamespace("duckdb", quietly = TRUE)) local({
  con <- rduckvep_connect()
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
  expect_true(is.data.frame(DBI::dbGetQuery(con, "SELECT duckvep_phase_call([0,1], [true,false]) AS phase")))
  expect_identical(DBI::dbGetQuery(con,
    "SELECT duckvep_repeat_alleles([{unit:'A',count:1}], [{unit:'C',count:2}], TRUE).alternate AS allele")$allele,
    "CC")
})

# Caller configuration reaches the database and the signed extension still loads.
if (requireNamespace("duckdb", quietly = TRUE)) local({
  con <- rduckvep_connect(config = list(allow_unsigned_extensions = "true", threads = "1"))
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
  setting <- function(name) {
    as.character(DBI::dbGetQuery(con, sprintf("SELECT current_setting('%s') AS value", name))$value)
  }
  expect_true(tolower(setting("allow_unsigned_extensions")) %in% c("true", "1"))
  expect_identical(setting("threads"), "1")
  expect_identical(tolower(setting("autoload_known_extensions")), "false")
  expect_true(is.data.frame(DBI::dbGetQuery(con, "SELECT duckvep_phase_call([0,1], [true,false]) AS phase")))
  expect_error(rduckvep_connect(config = list("true")), "named list")
})
