# Enumerate all nonempty active sets for nine columns. Tiny diagonal stabilization
# matches the FT10 experiment and accommodates identical constant predictions.
gp_constrained_stack <- function(oof, y, target=NULL) {
  O <- as.matrix(oof)
  valid <- function(x) is.numeric(x) && nrow(x)>0 && all(is.finite(x)) &&
    !is.null(rownames(x)) && !is.null(colnames(x)) &&
    !anyNA(dimnames(x)[[1]]) && !anyNA(dimnames(x)[[2]]) &&
    all(nzchar(rownames(x))) && all(nzchar(colnames(x))) &&
    !anyDuplicated(rownames(x)) && !anyDuplicated(colnames(x))
  if(!valid(O) || !is.numeric(y) || !is.null(dim(y)) || anyDuplicated(names(y)) ||
     !setequal(rownames(O),names(y))) stop("Supply finite, uniquely labelled OOF predictions and matching named outcomes.")
  Y <- y[rownames(O)]
  n <- ncol(O)
  stopifnot(n>=2,n<=9,identical(rownames(O),names(Y)),all(is.finite(O)),all(is.finite(Y)))
  # Sum(w)=1 makes (O - Y)w equal to Ow - Y. Scale the residual
  # Gram matrix to keep the equality constraint well conditioned.
  D <- crossprod(O-Y)
  scale <- max(1,max(diag(D)))
  penalty <- max(1e-7,scale*1e-12)
  D <- D/scale + diag(penalty/scale,n)
  h <- numeric(n)
  best <- Inf
  for(mask in seq_len(2^n-1)) {
    j <- which(as.logical(intToBits(mask)[seq_len(n)]))
    a <- solve(rbind(cbind(D[j,j,drop=FALSE],1),c(rep(1,length(j)),0)),c(h[j],1))
    if(any(a[seq_along(j)] < -1e-9)) next
    w <- numeric(n)
    w[j] <- pmax(0,a[seq_along(j)])
    w <- w/sum(w)
    loss <- sum((O%*%w-Y)^2)+penalty*sum(w*w)
    if(loss<best) {best <- loss; weights <- w}
  }
  names(weights) <- colnames(O)
  pred <- NULL
  if(!is.null(target)) {
    Tm <- as.matrix(target)
    if(!valid(Tm) || !setequal(colnames(Tm),names(weights)) ||
       length(intersect(rownames(Tm),rownames(O)))) stop("Check target sample IDs and model columns.")
    pred <- stats::setNames(as.numeric(Tm[,names(weights),drop=FALSE]%*%weights),rownames(Tm))
  }
  list(weights=weights,predictions=pred)
}

.gp_stack_split <- function(s, target, models, map, encoding, selection, preprocessing,
                            controls, seed, groups, k, tune, grids, folds) {
  ids <- s$train_ids
  units <- if(is.null(groups)) ids else as.character(groups[ids])
  u <- unique(units)
  if(anyNA(units) || length(u)<k) stop("Too few training groups for stacking.")
  assignment <- .gp_seed(seed, sample(rep(seq_len(k), length.out=length(u))))
  fold <- stats::setNames(assignment[match(units,u)],ids)
  O <- matrix(NA_real_,length(ids),length(models),dimnames=list(ids,models))
  for(j in seq_len(k)) {
    tr <- ids[fold!=j]
    va <- ids[fold==j]
    labels <- s$y_train
    labels[va] <- NA_real_
    p <- .gp_prepare_ids(s$X_train, labels, tr, va, map, encoding, selection, preprocessing, seed)
    for(m in models) {
      cfg <- controls[[m]] %||% list()
      if(tune) cfg <- gp_tune(s$X_train[tr,,drop=FALSE],labels[tr],m,
        grids[[m]] %||% gp_tuning_grid(m),map,encoding,selection,preprocessing,
        cfg,folds,seed,groups)$control
      if(m %in% c("dnn","cnn","rnn","dnn_rnn")) keras3::clear_session()
      pr <- gp_fit(p,m,seed,cfg,score=FALSE)$predictions
      O[va,m] <- pr$predicted[match(va,pr$sample)]
    }
  }
  c(gp_constrained_stack(O,s$y_train,target),list(oof=O,fold=fold))
}
