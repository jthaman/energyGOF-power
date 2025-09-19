devtools::load_all('~/projects/energyGOF')
library(data.table)
library(goftest)
library(vsgoftest)

design <- list(
    Normal = list(
        name = "normal",
        type = "real",
        nulld = normal_dist(0, 1),
        sampler = "rnorm",
        densfun = "dnorm",
        cdf = "pnorm",
        par = expand.grid(
            n = seq(10, 100, 10)
            mean = seq(-5, 5, 2),
            sd = seq(1, 5, 1))
    ),
    Cauchy = list(
        name = "cauchy",
        type = "real",
        nulld = NULL,
        sampler = "rcauchy",
        densfun = "dcauchy",
        cdf = "pcauchy",
        par = expand.grid(
            n = seq(10, 100, 10),
            location = seq(-5, 5, 2),
            scale = seq(1, 5, 1))
    ),
    T = list(
        name = "Student's T",
        type = "real",
        nulld = NULL,
        sampler = "rt",
        densfun = "dt",
        cdf = "pt",
        par = expand.grid(
            n = seq(10, 100, 10),
            df = seq(1, 20, 4))
    )

)

gof_test <- function(x, Dnull, Dalt, nsim) {
    AD <- do.call(ad.test, list(x = x, null = Dnull$cdf, Dalt$par))
    CvM <- do.call(cvm.test, list(x = x, null = Dnull$cdf, Dalt$par))
    VS <- do.call(vs.test, list(x = x, null = Dnull$densfun,
                                param = Dalt$par, simulate.p.value = TRUE))
    E <- do.call(egofd, list(x = x, null = Dnull$name, par, nsim = nsim_boot))
}


sim <- function(design, nsim_mc, nsim_boot) {
    out <- data.table(null = character(),
                      nullpar = character(),
                      N = numeric(),
                      alternative = character(),
                      altpar = character(),
                      pval = numeric())

    ## For each null distribution...
    for (i in seq_along(design)) {
        Dnull <- design[[i]]
        if (is.null(Dnull$null)) next
        ## For each alternative distribution...
        for (j in i:length(design)) {
            Dalt <- design[[j]]
            if (Dnull$type != Dalt$type) next
            ## For each parameter set in each distribution...
            for (k in seq_len(nrow(Dalt$par))) {
                ## For each Monte Carlo Rep...
                for (l in seq_len(nsim_mc)) {
                    thispar <- unlist(Dalt$par[k, ])
                    dat <- do.call(Dalt$sampler, list(thispar))
                    out <- rbind(out,
                                 data.frame(
                                     null = paste(Dnull$name),
                                     nullpar = paste(Dnull$null$par, collapse = " "),
                                     N = n_samp,
                                     alternative = paste(Dalt$name),
                                     altpar = paste(thispar, collapse = " "),
                                     pval = test$p.value))
                }
            }
        }
    }
    out
}

out <- sim(design, 10, 10, 10)
