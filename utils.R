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
