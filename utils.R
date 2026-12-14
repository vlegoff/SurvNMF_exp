# Helpers of the SurvNMF experiments

get_risk_set = function(y, t) {
    return(y[,1]>=t)
}

# Smallest penalties setting beta (resp. W) to 0: largest absolute gradient of
# the Cox negative log-likelihood in beta at beta = 0, and largest gradient of
# the NMF loss in W at W = 0, given H
estimate_lambda_max = function(W, y, X, H) {
    haz = rep(1, nrow(W))
    rs <- 1*t(sapply(y[,1], \(ti) get_risk_set(y, ti)))
    P = haz %*% t(1/(rs%*%haz)) * t(rs)
    mu = P%*%y[,2] - y[,2]
    lambda_max_beta = max(abs(t(W)%*%mu))
    lambda_max_W = max(X%*%t(H))
    return(list(beta=lambda_max_beta, W=lambda_max_W))
}

# Truncated SVD of X, as a SurvPCA fit without the survival term (c2 = 0, for
# which it is the optimum of SurvPCA): X ~ W diag(sigma) H, with the same
# scaling of X as SurvPCA, so that predict.SurvPCA applies to it. beta = 0.
svd_pca = function(X, y, k, center=TRUE, scale=TRUE, scale_frob=FALSE) {
    X = scale(X, center=center, scale=scale)
    scaling = list(
        centers=attr(X, "scaled:center"),
        sds=attr(X, "scaled:scale"),
        normX=if (scale_frob) norm(X, "F") else NULL
    )
    if (scale_frob) X = X/scaling$normX
    s = svd(X, nu=k, nv=k)
    structure(list(
        W=s$u, H=t(s$v), sigma=s$d[1:k], beta=rep(0, k),
        params=list(k=k, c1=1, c2=0, center=center, scale=scale,
                    scale_frob=scale_frob),
        scaling=scaling, y=list(y=y)
    ), class="SurvPCA")
}
