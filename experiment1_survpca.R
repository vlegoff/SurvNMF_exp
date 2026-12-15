library(data.table)
library(batchtools)

devtools::install_local("../SurvNMF")

# packages and source: loaded in this session and on every worker (functions
# defined in this script's global environment are not sent to the workers)
reg = makeExperimentRegistry(file.dir="registries/experiment1_survpca_20261214",
    seed=1, packages=c("data.table", "SurvNMF"),
    source=c("utils.R", "metrics.R"))

clearRegistry()
# PCA model: X = W diag(sigma) H + E (W centered, so w_mean has no effect)
problem1 = function(data, job, n, p_ratio, k_tot, k_star, snr, pcens, maxt,
    train_split, empirical=FALSE, w_mean=2, h_mean=2, idd_noise=0) {
    # Problem parameters: all the arguments but data and job
    params = mget(setdiff(names(formals(sys.function())), c("data", "job")))
    data = simulate_data_pca(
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
        center=TRUE,
        empirical=empirical,
        lambda=4, nu=5
    )
    list(data=data, params=params)
}
addProblem(name="problem1", data=NULL, fun=problem1, seed=42)

pca_cox_wrapper = function(
    data, job, instance, seed, k, eta, alpha1, lambda1, use_procrustes,
    maxiter=2000, n_inits=10, tol=1e-06,
    center=TRUE, scale=FALSE, scale_frob=FALSE
) {
    # Algorithm parameters, as given (before the rescaling of lambda1)
    algo_params = mget(setdiff(names(formals(sys.function())),
                                c("data", "job", "instance")))
    # instance: simulated data and problem parameters (see problem1)
    problem_params = instance$params
    instance = instance$data
    c1 = 1-eta
    c2 = eta
    # Without the survival term, the optimum of SurvPCA is the truncated SVD
    fit0 = svd_pca(instance$train$X, instance$train$y, k=k,
                   center=center, scale=scale, scale_frob=scale_frob)
    if (eta!=0) {
        # Only the beta part of lambda_max is used (no penalty on W)
        lambda_max = estimate_lambda_max(fit0$W, instance$train$y,
                                         instance$train$X, fit0$H)
        lambda1 = lambda1*c2*lambda_max$beta/max(alpha1, 1e-03)
        fit = SurvPCA(
            instance$train$X, instance$train$y, k=k, c1=c1, c2=c2,
            alpha1=alpha1, lambda1=lambda1,
            n_inits=n_inits, maxiter=maxiter,
            verbose=FALSE, print_freq=1000, tol=tol,
            use_cpp=TRUE, use_procrustes=use_procrustes,
            reduce_X=ncol(instance$train$X) > nrow(instance$train$X),
            center=center, scale=scale, scale_frob=scale_frob
        )
    } else fit = fit0

    # Without the survival term (c2 = 0), beta = 0: the metrics then use the
    # coefficients of a Cox model fitted afterwards on the training W
    beta_posthoc = c2 <= 0
    beta_eval = if (beta_posthoc) cox_on_W(fit$W, instance$train$y) else fit$beta

    eval = evaluate_fit(fit, instance, beta=beta_eval)
    eval$metrics[, beta_posthoc := beta_posthoc]

    return(list(metrics=eval$metrics, params=problem_params,
                algo_params=algo_params))
}
addAlgorithm(name="pca_cox", fun=pca_cox_wrapper)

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

# eta = 0: truncated SVD, where alpha1, lambda1 and use_procrustes have no
# effect, hence a single job per k
ades = list(
    pca_cox=rbind(
        CJ(
            k=c(3, 5),
            eta=c(0.2, 0.5, 0.8),
            alpha1=c(0, 0.2, 0.5),
            lambda1=c(pracma::logspace(-2, 0, n=20)),
            use_procrustes=c(TRUE, FALSE),
            seed=42,
            maxiter=2000,
            tol=1e-08,
            n_inits=100
        ),
        CJ(
            k=c(3, 5),
            eta=0,
            alpha1=0,
            lambda1=0,
            use_procrustes=FALSE,
            seed=42,
            maxiter=2000,
            tol=1e-08,
            n_inits=100
        )
    )
)
addExperiments(pdes, ades, repls=20)

tab = unwrap(getJobPars())

test1 = testJob(1)

test1$metrics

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
