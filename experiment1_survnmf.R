library(data.table)
library(batchtools)
reg = makeExperimentRegistry(file.dir="registries/experiment1_20261212", seed=1)

devtools::install_local("../SurvNMF")

clearRegistry()
problem1 = function(data, job, n, p_ratio, k_tot, k_star, snr, pcens, maxt,
    train_split, empirical=FALSE, w_mean=2, h_mean=2) {
    data = simulate_data_hals(
        n=n,
        p_ratio=p_ratio,
        k_tot=k_tot,
        k_star=k_star,
        snr=snr,
        pcens=pcens,
        maxt=maxt, 
        train_split=train_split,
        w_mean=w_mean,
        h_mean=h_mean,
        iid_noise=idd_noise,
        empirical=empirical,
        lambda=4, nu=5
    )
}
addProblem(name="problem1", data=NULL, fun=problem1, seed=42)

get_risk_set = function(y, t) {
    return(y[,1]>=t)
}
estimate_lambda_max = function(W, y) {
    haz = rep(1, nrow(W))
    rs <- 1*t(sapply(y[,1], \(ti) get_risk_set(y, ti)))
    P = haz %*% t(1/(rs%*%haz)) * t(rs)
    mu = P%*%y[,2] - y[,2]
    H = diag(as.numeric(P%*%y[,2])) - P%*%diag(y[,2])%*%t(P)
    lambda_max_beta = max(t(W)%*%mu)
    lambda_max_W = max(instance$train$X%*%t(fit0$H))
    return(list(beta=lambda_max_beta, W=lambda_max_W))
}

hals_cox_wrapper = function(
    data, job, instance, seed, k, eta, alpha1, lambda1, alpha2, lambda2,
    maxiter=2000,, n_inits=10, tol=1e-06,
    center=FALSE, scale=FALSE, scale_frob=FALSE
) {
    c1 = 1-eta
    c2 = eta
    fit0 = SurvNMF(
        instance$train$X, instance$train$y, k=k, c1=1, c2=0,
        alpha1=0, lambda1=0, alpha2=0, lambda2=0,
        n_inits=n_inits, maxiter=maxiter,
        verbose=FALSE, print_freq=1000, tol=tol,
        use_cpp=TRUE, use_cd=FALSE,
        center=center, scale=scale, scale_frob=scale_frob
    )
    if (eta!=0) {
        lambda_max = estimate_lambda_max(fit0$W, instance$train$y)
        lambda1 = lambda1*(c2/nrow(instance$train$X))*lambda_max$beta/max(alpha1, 1e-03)
        lambda2 = lambda2*c1*lambda_max$W/max(alpha1, 1e-03)
        fit = SurvNMF(
            instance$train$X, instance$train$y, k=k, c1=1, c2=0,
            alpha1=alpha1, lambda1=lambda1, alpha2=alpha2, lambda2=lambda2,
            n_inits=n_inits, maxiter=maxiter,
            verbose=FALSE, print_freq=1000, tol=tol,
            use_cpp=TRUE, use_cd=FALSE,
            center=center, scale=scale, scale_frob=scale_frob
        )
    } else fit = fit0
    return(list(data=instance, W=fit$W, H=fit$H, beta=fit$beta,
                pred=pred, fit=fit))
}
addAlgorithm(name="hals_cox", fun=hals_cox_wrapper)

problem1 = function(data, job, n, p_ratio, k_tot, k_star, snr, pcens, maxt,
    train_split, empirical=FALSE, w_mean=2, h_mean=2) {
pdes = list(
    problem1=CJ(
        n=100,
        p_ratio=c(1e-1, 1, 10),
        k_tot=5,
        k_star=c(3),
        snr=c(1e-3, 1e-2, 1e-1, 1),
        pcens=0.1,
        maxt=5,
        train_split=0.8,
        empirical=TRUE,
        w_mean=2,
        h_mean=2)
)

ades = list(
    hals_cox=CJ(
        k=c(3, 5),
        eta=c(0, 0.2, 0.5, 0.8),
        alpha1=c(0, 0.2, 0.5),
        lambda1=c(pracma::logspace(-2, 0, n=20)),
        alpha2=c(0, 0.2, 0.5),
        lambda2=c(pracma::logspace(-2, 0, n=20)),
        seed=42,
        maxiter=2000,
        tol=1e-08,
        n_inits=10
)
addExperiments(pdes, ades, repls=20)

tab = unwrap(getJobPars())

test1 = testJob(360)

test1 = testJob(3601)

test1 = testJob(41)

test2 = testJob(1800)

test2 = testJob(5276)

plot(test1$nmf$crit$crit[-1], log="xy")

any(diff(test2$crit)>0)
which(diff(test2$crit)>0)

library(benchbatch)
resources = list(
    walltime=60*60*24,
    ntasks=400,
    mem="10G",
    log="logs",
    partition="normal")
benchbatch::run(reg, cluster="pegasus", resources=resources, resubmit_not_finished=T,
    resubmit_errors=F)

getStatus()
