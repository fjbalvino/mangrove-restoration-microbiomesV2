# Three-state component logic: absent (0), met (1), or unassessed (2).
split_top <- function(s, mode) {
  chars <- strsplit(s, "", fixed = TRUE)[[1]]
  depth <- 0L
  start <- 1L
  out <- character()
  for (i in seq_along(chars)) {
    ch <- chars[i]
    if (ch == "(")
      depth <- depth + 1L
    if (ch == ")")
      depth <- depth - 1L
    assert(depth >= 0, "Unbalanced parentheses")
    if (depth == 0 && ((mode == "space" && grepl("\\s", ch)) || ch == mode)) {
      part <- if (i > start)
        trimws(substr(s, start, i - 1L)) else ""
      if (nzchar(part))
        out <- c(out, part) else if (mode != "space")
        stop("Empty alternative")
      start <- i + 1L
    }
  }
  assert(depth == 0, "Unbalanced parentheses")
  part <- if (start <= nchar(s))
    trimws(substr(s, start, nchar(s))) else ""
  if (nzchar(part))
    out <- c(out, part) else if (mode != "space")
    stop("Empty alternative")
  out
}
unwrap <- function(s) {
  repeat {
    if (!startsWith(s, "(") || !endsWith(s, ")"))
      break
    chars <- strsplit(s, "", fixed = TRUE)[[1]]
    depth <- 0L
    closed <- FALSE
    for (i in seq_along(chars)) {
      depth <- depth + (chars[i] == "(") - (chars[i] == ")")
      if (depth == 0) {
        closed <- i == length(chars)
        break
      }
    }
    if (!closed)
      break
    s <- trimws(substr(s, 2, nchar(s) - 1))
  }
  s
}
parse_rule <- function(s, modules = NULL, stack = character()) {
  s <- unwrap(trimws(s))
  assert(nzchar(s), "Empty rule")
  parts <- split_top(s, "space")
  if (length(parts) > 1)
    return(list(op = "and", x = lapply(parts, parse_rule, modules = modules, stack = stack)))
  parts <- split_top(s, ",")
  if (length(parts) > 1)
    return(list(op = "or", x = lapply(parts, parse_rule, modules = modules, stack = stack)))
  chars <- strsplit(s, "", fixed = TRUE)[[1]]
  depth <- 0L
  start <- 1L
  sign <- "+"
  terms <- list()
  for (i in seq_along(chars)) {
    ch <- chars[i]
    depth <- depth + (ch == "(") - (ch == ")")
    if (depth == 0 && ch %in% c("+", "-")) {
      if (i > start)
        terms[[length(terms) + 1L]] <- list(sign, substr(s, start, i - 1L)) else if (i != 1L)
        stop("Consecutive operators")
      sign <- ch
      start <- i + 1L
    }
  }
  if (start > 1L) {
    terms[[length(terms) + 1L]] <- list(sign, if (start <= nchar(s)) substr(s, start, nchar(s)) else "")
    children <- lapply(terms, function(a) {
      v <- parse_rule(a[[2]], modules, stack)
      if (a[[1]] == "-")
        list(op = "optional", x = list(v)) else v
    })
    return(list(op = "and", x = children))
  }
  if (grepl("^K[0-9]{5}$", s))
    return(list(op = "ko", x = s))
  if (grepl("^M[0-9]{5}$", s)) {
    assert(!is.null(modules) && s %in% names(modules), paste("Unresolved module", s))
    assert(!s %in% stack, "Recursive module")
    return(parse_rule(modules[[s]], modules, c(stack, s)))
  }
  stop("Unsupported rule token: ", s)
}
rule_kos <- function(tree, include_optional = FALSE) {
  if (tree$op == "ko")
    return(tree$x)
  if (tree$op == "optional" && !include_optional)
    return(character())
  unique(unlist(lapply(tree$x, rule_kos, include_optional = include_optional)))
}
evaluate_rule <- function(tree, values, n) {
  if (tree$op == "ko") {
    if (tree$x %in% names(values))
      return(values[[tree$x]])
    return(rep(2L, n))
  }
  if (tree$op == "optional")
    return(rep(1L, n))
  v <- do.call(rbind, lapply(tree$x, evaluate_rule, values = values, n = n))
  if (tree$op == "and")
    return(ifelse(colSums(v == 0) > 0, 0L, ifelse(colSums(v == 2) > 0, 2L, 1L)))
  if (tree$op == "or")
    return(ifelse(colSums(v == 1) > 0, 1L, ifelse(colSums(v == 2) > 0, 2L, 0L)))
  stop("Unknown rule operator")
}
extract_kos <- function(s) sort(unique(unlist(regmatches(s, gregexpr("K[0-9]{5}", s)))))
