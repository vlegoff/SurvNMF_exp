library(data.table)
library(batchtools)

devtools::install_local("../SurvNMF")

# packages and source: loaded in this session and on every worker (functions
# defined in this script's global environment are not sent to the workers)
reg = makeExperimentRegistry(file.dir="registries/experiment1_20261212", seed=1,
    packages=c("data.table", "SurvNMF"), source=c("utils.R", "metrics.R"))

clearRegistry()
problem1 = function(data, job, n, p_ratio, k_tot, k_star, snr, pcens, maxt,
    train_split, empirical=FALSE, w_mean=2, h_mean=2, idd_noise=0) {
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

hals_cox_wrapper = function(
    data, job, instance, seed, k, eta, alpha1, lambda1, alpha2, lambda2,
    maxiter=2000, n_inits=10, tol=1e-06,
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
        lambda_max = estimate_lambda_max(fit0$W, instance$train$y,
                                         instance$train$X, fit0$H)
        lambda1 = lambda1*(c2/nrow(instance$train$X))*lambda_max$beta/max(alpha1, 1e-03)
        lambda2 = lambda2*c1*lambda_max$W/max(alpha2, 1e-03)
        fit = SurvNMF(
            instance$train$X, instance$train$y, k=k, c1=c1, c2=c2,
            alpha1=alpha1, lambda1=lambda1, alpha2=alpha2, lambda2=lambda2,
            n_inits=n_inits, maxiter=maxiter,
            verbose=FALSE, print_freq=1000, tol=tol,
            use_cpp=TRUE, use_cd=FALSE,
            center=center, scale=scale, scale_frob=scale_frob
        )
    } else fit = fit0

    # Without the survival term (c2 = 0), beta = 0: the metrics then use the
    # coefficients of a Cox model fitted afterwards on the training W
    beta_posthoc = c2 <= 0
    beta_eval = if (beta_posthoc) cox_on_W(fit$W, instance$train$y) else fit$beta

    pred = predict(fit, instance$test$X)
    pred$eta = as.numeric(pred$W %*% beta_eval)
    eval = evaluate_fit(fit, instance, beta=beta_eval)
    eval$metrics[, beta_posthoc := beta_posthoc]

    return(list(data=instance, W=fit$W, H=fit$H, beta=fit$beta,
                beta_eval=beta_eval, beta_posthoc=beta_posthoc,
                pred=pred, metrics=eval$metrics, brier=eval$brier, fit=fit))
}
addAlgorithm(name="hals_cox", fun=hals_cox_wrapper)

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
        h_mean=2,
        idd_noise=0)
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
        n_inits=100
    )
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
