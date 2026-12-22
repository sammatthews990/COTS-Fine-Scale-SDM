# Helpers for the fine-scale connectivity appraisal (43).
#
# Notation: P[i, j] = probability that a larva released at sub-reef site i
# settles at site j (rows = sources). w = larval production per site
# (area x adult density). F = w * P is settlement flux.

# GBRMPA reef ID from a program or hindcast reef name, e.g.
# "Startle Reefs (15-028)" -> "15-028".
reef_id_from_name <- function(x) {
  out <- sub("^.*\\(([0-9]{2}-[0-9]{3}[a-z]?)\\)\\s*$", "\\1", x)
  ifelse(grepl("^[0-9]{2}-[0-9]{3}[a-z]?$", out), out, NA_character_)
}

# Group-sum a site x site matrix into a group x group matrix.
group_sum <- function(M, g) {
  f <- factor(g)
  G <- stats::model.matrix(~ 0 + f)
  colnames(G) <- levels(f)
  out <- crossprod(G, M %*% G)
  dimnames(out) <- list(levels(f), levels(f))
  out
}

# Share of each source's settlement that would fall beyond the north and south
# limits of the site domain, estimated from the along-shelf (northing) kernel
# observed by sources for which that displacement lies inside the domain.
#   W:       source x destination weights (P for out-strength; for in-strength
#            pass t(w * P), so rows are destinations and "displacement" is
#            where the larvae came from)
#   y:       northing of each row's site (m); y_dest: northing of the columns
#   limits:  c(ymin, ymax) of the site domain (m)
#   stratum: kernel stratum for each row (e.g. outer barrier vs shelf)
# Returns the per-row truncated share t and the stratum kernels.
edge_truncation <- function(W, y, y_dest = y, limits, stratum, bin_km = 5) {
  bin <- bin_km * 1000
  delta <- outer(y, y_dest, function(a, b) b - a)          # column minus row
  span <- c(floor((limits[1] - max(y)) / bin), ceiling((limits[2] - min(y)) / bin))
  ks <- seq(span[1], span[2] - 1)
  idx <- floor(delta / bin)
  mass <- vapply(ks, function(k) rowSums(W * (idx == k)), numeric(nrow(W)))  # row x bin
  lo <- ks * bin
  hi <- lo + bin
  observed <- outer(limits[1] - y, lo, function(a, b) b >= a) & outer(limits[2] - y, hi, function(a, b) b <= a)
  kernels <- lapply(split(seq_len(nrow(W)), stratum), function(rows) {
    obs <- observed[rows, , drop = FALSE]
    f <- colSums(mass[rows, , drop = FALSE] * obs) / pmax(colSums(obs), 1)
    f[colSums(obs) == 0] <- 0
    data.frame(k = ks, from_km = lo / 1000, to_km = hi / 1000, mass = f, n_rows = colSums(obs))
  })
  t <- numeric(nrow(W))
  for (s in names(kernels)) {
    rows <- which(stratum == s)
    f <- kernels[[s]]$mass
    t[rows] <- as.vector((!observed[rows, , drop = FALSE]) %*% f) / sum(f)
  }
  list(share = t, kernels = dplyr::bind_rows(kernels, .id = "stratum"))
}

# Distance-only control: each source's off-reef settlement redistributed over
# off-reef destinations by an isotropic kernel of centroid distance (fitted to
# the hydrodynamic matrix, per unit destination area), keeping each source's
# off-reef total. Within-reef entries are kept as observed.
distance_null <- function(P, d_km, area, external, bin_km = 1) {
  b <- floor(d_km / bin_km)
  num <- tapply(P[external], b[external], sum)
  den <- tapply((matrix(area, nrow(P), ncol(P), byrow = TRUE))[external], b[external], sum)
  k <- num / den
  kv <- k[match(b, as.integer(names(k)))]
  N <- matrix(kv, nrow(P)) * matrix(area, nrow(P), ncol(P), byrow = TRUE) * external
  N[is.na(N)] <- 0
  scale <- rowSums(P * external) / pmax(rowSums(N), 1e-300)
  N <- N * scale
  N[!external] <- P[!external]
  list(matrix = N, kernel = data.frame(from_km = as.integer(names(k)) * bin_km, per_m2 = as.vector(k)))
}

# Within-group concentration: share of the group's total received by its
# top `top` share of area when sites are ranked by per-area value, and the
# area-weighted Gini coefficient. Uniform supply gives share = top, Gini = 0.
area_concentration <- function(value, area, top = 0.2) {
  ok <- is.finite(value) & area > 0
  value <- value[ok]
  area <- area[ok]
  o <- order(value / area, decreasing = TRUE)
  ca <- cumsum(area[o]) / sum(area)
  cv <- cumsum(value[o]) / sum(value)
  share <- stats::approx(c(0, ca), c(0, cv), xout = top, ties = "ordered")$y
  # Gini from the Lorenz curve (ascending order).
  la <- c(0, cumsum(area[rev(o)]) / sum(area))
  lv <- c(0, cumsum(value[rev(o)]) / sum(value))
  gini <- 1 - sum(diff(la) * (head(lv, -1) + tail(lv, -1)))
  c(top_share = share, gini = gini)
}

# Pooled within-group AUC with a cluster bootstrap over groups.
auc_with_ci <- function(score, truth, group, B = 1000, seed = 43) {
  est <- within_group_auc(score, truth, group)
  set.seed(seed)
  groups <- unique(group)
  idx <- split(seq_along(group), group)
  # Resampled groups are relabelled so duplicates count as separate groups.
  boots <- vapply(seq_len(B), function(b) {
    pick <- sample(groups, replace = TRUE)
    rows <- unlist(idx[pick], use.names = FALSE)
    lab <- rep(seq_along(pick), lengths(idx[pick]))
    within_group_auc(score[rows], truth[rows], lab)
  }, numeric(1))
  c(auc = est, lo = unname(stats::quantile(boots, 0.025, na.rm = TRUE)),
    hi = unname(stats::quantile(boots, 0.975, na.rm = TRUE)))
}

# Paired bootstrap of the difference in pooled within-group AUC (a - b).
auc_difference <- function(score_a, score_b, truth, group, B = 1000, seed = 43) {
  set.seed(seed)
  groups <- unique(group)
  idx <- split(seq_along(group), group)
  est <- within_group_auc(score_a, truth, group) - within_group_auc(score_b, truth, group)
  boots <- vapply(seq_len(B), function(b) {
    pick <- sample(groups, replace = TRUE)
    rows <- unlist(idx[pick], use.names = FALSE)
    lab <- rep(seq_along(pick), lengths(idx[pick]))
    within_group_auc(score_a[rows], truth[rows], lab) - within_group_auc(score_b[rows], truth[rows], lab)
  }, numeric(1))
  c(diff = est, lo = unname(stats::quantile(boots, 0.025, na.rm = TRUE)),
    hi = unname(stats::quantile(boots, 0.975, na.rm = TRUE)))
}
