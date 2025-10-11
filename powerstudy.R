devtools::load_all('~/projects/energyGOF')
library(data.table)
library(goftest)
library(vsgoftest)
library(DistributionTest)
options(error = utils::recover)

design <- list(
    Normal = list(
        name = "normal",
        type = "real",
        nullp = TRUE,
        nullpar = c(mean = 0, sd = 1),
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

gof_test_simple <- function(x, Dnull, nsim_boot) {
    KS <- do.call(ks.test,
                  c(list(x = x,
                         y = Dnull$cdf),
                    Dnull$par))
    AD <- do.call(ad.test,
                  c(list(x = x,
                         null = Dnull$cdf,
                         estimated = FALSE,
                         nullname = Dnull$name),
                    Dnull$par))
    CvM <- do.call(cvm.test,
                   c(list(x = x,
                          null = Dnull$cdf,
                          estimated = FALSE,
                          nullname = Dnull$name),
                     Dnull$par))
    VS <- do.call(vs.test,
                  list(x = x,
                       densfun = Dnull$densfun,
                       param = Dnull$par,
                       simulate.p.value = FALSE))

    E <- do.call(egof.test,
                 c(list(x = x,
                        y = Dnull$name,
                        nsim = nsim_boot),
                   Dnull$par))
    list(KS = KS$p.value,
         AD = AD$p.value,
         CvM = CvM$p.value,
         VS = VS$p.value,
         E = E$p.value)
}

sim <- function(design, nsim_mc, nsim_boot) {
    out <- data.table(null = character(),
                      nullpar = character(),
                      N = numeric(),
                      alternative = character(),
                      altpar = character(),
                      KS = numeric(),
                      AD = numeric(),
                      CvM = numeric(),
                      VS = numeric(),
                      E = numeric())
    ## For each null distribution...
    for (i in seq_along(design)) {
        print(i)
        Dnull <- design[[i]]
        if (Dnull$nullp) next
        ## For each alternative distribution...
        for (j in seq_along(design)) {
            print(j)
            Dalt <- design[[j]]
            if (Dnull$type != Dalt$type) next
            ## For each parameter set in each distribution...
            for (k in seq_len(nrow(Dalt$par))) {
                ## For each Monte Carlo Rep...
                print(k)
                for (l in seq_len(nsim_mc)) {
                    print(l)
                    thispar <- unlist(Dalt$par[k, ])
                    dat <- do.call(Dalt$sampler,
                                   c(n = 10, #sample size
                                     list(thispar)))
                    tests <- gof_test_simple(dat, Dnull, nsim_boot)
                    out <- rbind(out,
                                 data.table(
                                     null = paste(Dnull$name),
                                     nullpar = paste(Dnull$nullpar,
                                                     collapse = " "),
                                     N = 10,
                                     alternative = paste(Dalt$name),
                                     altpar = paste(thispar, collapse = " "),
                                     KS = tests$KS,
                                     AD = tests$AD,
                                     CvM = tests$CvM,
                                     VS = tests$VS,
                                     E = tests$E))
                }
            }
        }
    }
    out
}

sim(design, 10, 10)
