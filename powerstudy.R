devtools::load_all('~/projects/energyGOF')
library(data.table)
library(tidyr)

design <- list(
    Normal = list(
        name = "Normal",
        type = "Real",
        null = normal_dist(0, 1),
        sampler = "rnorm",
        par = expand.grid(mean = seq(-5, 5, 3),
                          sd = seq(1, 5, 1))
    ),
    Cauchy = list(
        name = "Cauchy",
        type = "Real",
        sampler = "rcauchy",
        null = NULL,
        par = expand.grid(location = seq(-5, 5, 3),
                          scale = seq(1, 5, 1))
    )
)


sim <- function(design, nsim_mc, nsim_boot, n_samp) {
    out <- data.table(null = character(),
                      nullpar = character(),
                      N = numeric(),
                      alternative = character(),
                      altpar = character(),
                      pval = numeric())

    ## For each null distribution...
    for (i in seq_along(design)) {
        D_null <- design[[i]]
        if (is.null(D_null$null)) next
        ## For each alternative distribution...
        for (j in i:length(design)) {
            D_alt <- design[[j]]
            if (D_null$type != D_alt$type) next
            ## For each parameter set in each distribution...
            for (k in seq_len(nrow(D_alt$par))) {
                ## For each Monte Carlo Rep...
                for (l in seq_len(nsim_mc)) {
                    thispar <- unlist(D_alt$par[k, ])
                    dat <- do.call(D_alt$sampler, list(n = n_samp, thispar))
                    test <- egofd(dat, D_null$null, nsim_boot)
                    out <- rbind(out,
                                 data.frame(
                                     null = paste(D_null$name),
                                     nullpar = paste(D_null$null$par, collapse = " "),
                                     N = n_samp,
                                     alternative = paste(D_alt$name),
                                     altpar = paste(thispar, collapse = " "),
                                     pval = test$p.value))
                }
            }
        }
    }
    out
}

out <- sim(design, 10, 10, 10)
