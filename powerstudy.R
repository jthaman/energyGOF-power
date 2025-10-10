devtools::load_all('~/projects/energyGOF')
library(data.table)
library(goftest)
library(vsgoftest)
library(DistributionTest)
options(error = NULL)

design <- list(
    Normal = list(
        name = "normal",
        type = "real",
        nullp = TRUE,
        sampler = "rnorm",
        densfun = "dnorm",
        cdf = "pnorm",
        par = expand.grid(
            mean = seq(-5, 5, 2),
            sd = seq(1, 5, 1))
    ),
    Cauchy = list(
        name = "cauchy",
        type = "real",
        nullp = FALSE,
        sampler = "rcauchy",
        densfun = "dcauchy",
        cdf = "pcauchy",
        par = expand.grid(
            location = seq(-5, 5, 2),
            scale = seq(1, 5, 1))
    ),
    T = list(
        name = "Student's T",
        type = "real",
        nullp = FALSE,
        sampler = "rt",
        densfun = "dt",
        cdf = "pt",
        par = expand.grid(
            df = seq(1, 20, 4))
    )
)

gof_test_simple <- function(x, Dnull, Dalt, par, nsim_boot) {
    KS <- do.call(ks.test,
                  c(list(x = x,
                         y = Dnull$cdf),
                    par))
    AD <- do.call(ad.test,
                  c(list(x = x,
                         null = Dnull$cdf,
                         estimated = FALSE,
                         nullname = Dnull$name),
                    par))
    CvM <-do.call(cvm.test,
                  c(list(x = x,
                   null = Dnull$cdf,
                   estimated = FALSE,
                   nullname = Dnull$name),
              par))
    VS <- do.call(vs.test,
                  list(x = x,
                       densfun = Dnull$densfun,
                       param = par,
                       simulate.p.value = FALSE))

    E <- do.call(egof.test,
                 c(list(x = x,
                        y = Dnull$name,
                        nsim = nsim_boot),
                   par))
    list(KS = KS$p.value,
         AD = AD$p.value,
         CvM = CvM$p.value,
         VS = VS$p.value,
         E = E$p.value)
}

gof_test_simple(rnorm(100), Dnull, Dalt, par, 100)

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
                                 data.table(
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
