# Package hygiene (audit 2026-12-20): HEALTH-11 duplicate definitions.

test_that("no S4 method signature, class or top-level function is defined twice in R/ (HEALTH-11)", {
  rdir <- test_path("..", "..", "R")
  skip_if_not(dir.exists(rdir), "package sources not available")
  norm <- function(x) gsub("[[:space:]]+", "", paste(deparse(x), collapse = ""))
  seen <- list()
  for (f in list.files(rdir, pattern = "[.]R$", full.names = TRUE)) {
    for (e in as.list(parse(f, keep.source = FALSE))) {
      key <- NULL
      if (is.call(e) && (identical(e[[1]], as.name("<-")) || identical(e[[1]], as.name("="))) &&
          is.name(e[[2]]) && is.call(e[[3]]) && identical(e[[3]][[1]], as.name("function"))) {
        key <- paste("function", as.character(e[[2]]))
      } else if (is.call(e) && is.name(e[[1]]) &&
                 as.character(e[[1]]) %in% c("setMethod", "setClass")) {
        a <- as.list(e)[-1]
        nm <- names(a); if (is.null(nm)) nm <- rep("", length(a))
        if (identical(as.character(e[[1]]), "setClass")) {
          key <- paste("class", norm(a[[1]]))
        } else {
          g <- if ("f" %in% nm) a[["f"]] else a[[which(nm == "")[1]]]
          s <- if ("signature" %in% nm) a[["signature"]] else a[[which(nm == "")[2]]]
          key <- paste("method", norm(g), norm(eval(s)))
        }
      }
      if (!is.null(key)) seen[[key]] <- c(seen[[key]], basename(f))
    }
  }
  dups <- seen[lengths(seen) > 1]
  expect_equal(names(dups), character(0),
               info = paste(names(dups), vapply(dups, paste, "", collapse = ", "), sep = ": "))
})

test_that("ClusteredNeuroVec x[,,,t] takes one or several time points and x[] gives the array", {
  sp3 <- NeuroSpace(c(2L, 2L, 2L), c(1, 1, 1))
  mask <- LogicalNeuroVol(array(c(TRUE, TRUE, TRUE, FALSE), c(2, 2, 2)), sp3)
  ids <- c(1L, 2L, 1L, 2L, 1L, 2L)
  cvol <- ClusteredNeuroVol(mask, ids)
  sp4 <- NeuroSpace(c(2L, 2L, 2L, 3L), c(1, 1, 1))
  arr <- array(0, c(2, 2, 2, 3))
  for (t in 1:3) arr[, , , t] <- t
  cv <- ClusteredNeuroVec(DenseNeuroVec(arr, sp4), cvol)
  ts <- as.matrix(values(cv))           # T x K cluster means
  want <- array(NA_real_, c(2, 2, 2, 3))
  idx <- which(as.array(mask))
  for (t in 1:3) want[cbind(arrayInd(idx, c(2, 2, 2)), t)] <- ts[t, ids]
  one <- cv[, , , 2]
  expect_s4_class(one, "NeuroVol")
  expect_equal(as.array(one), want[, , , 2], check.attributes = FALSE)
  expect_equal(cv[, , , 2:3], want[, , , 2:3])
  expect_equal(cv[, , , 2, drop = FALSE], want[, , , 2, drop = FALSE])
  expect_equal(cv[], want)
  expect_error(cv[, , , 4], "time points")
})
