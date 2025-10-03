.newVariableName <- function(existing, proposed, max.length = 10L) {
  variable_name <- proposed
  while (variable_name %in% existing) {
    variable_name <- paste(sample(letters, max.length, TRUE), collapse = "")
  }
  variable_name
}