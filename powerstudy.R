devtools::load_all('~/projects/energyGOF')
library(data.table)
library(goftest)
library(vsgoftest)
library(DistributionTest)
options(error = NULL)
library(ggplot2)
library(RColorBrewer)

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
            mean = seq(-2, 2, 2),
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
            location = seq(-2, 2, 2),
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
                    Dnull$nullpar))
    AD <- do.call(ad.test,
                  c(list(x = x,
                         null = Dnull$cdf,
                         estimated = FALSE,
                         nullname = Dnull$name),
                    Dnull$nullpar))
    CvM <- do.call(cvm.test,
                   c(list(x = x,
                          null = Dnull$cdf,
                          estimated = FALSE,
                          nullname = Dnull$name),
                     Dnull$nullpar))
    vsdist <- c("dnorm", "dunif", "dlnorm", "dexp", "dgamma",
                "dweibull", "dpareto", "df", "dlaplace", "dbeta")
    if (Dnull$densfun %in% vsdist) {
        VS <- do.call(vs.test,
                      list(x = x,
                       densfun = Dnull$densfun,
                       param = Dnull$nullpar,
                       simulate.p.value = FALSE))
    } else {
        VS <- NA
    }
    E <- do.call(egof.test,
                 c(list(x = x,
                        y = Dnull$name,
                        nsim = nsim_boot),
                   Dnull$nullpar))
    list(KS = KS$p.value,
         AD = AD$p.value,
         CvM = CvM$p.value,
         VS = VS$p.value,
         E = E$p.value)
}

sim <- function(design, nsim_mc, nsim_boot) {
    out <- data.table(Null = character(),
                      Sample_size = numeric(),
                      Alternative = character(),
                      KS = numeric(),
                      AD = numeric(),
                      CvM = numeric(),
                      VS = numeric(),
                      E = numeric())
    ## For each null distribution...
    for (i in seq_along(design)) {
        print(paste("i:", i))
        Dnull <- design[[i]]
        if (!Dnull$nullp) next
        ## For each alternative distribution...
        for (j in seq_along(design)) {
            print(paste("j:", j))
            Dalt <- design[[j]]
            if (Dnull$type != Dalt$type) next
            ## For each parameter set in each distribution...
            for (k in seq_len(nrow(Dalt$par))) {
                ## For each Monte Carlo Rep...
                print(paste("k:", k))
                for (l in c(5, 10, 15, 20, 30)) {
                    for (m in seq_len(nsim_mc)) {
                        thispar <- unlist(Dalt$par[k, ])
                        dat <- do.call(Dalt$sampler,
                                       c(n = l,
                                         list(thispar)))
                        tests <- gof_test_simple(dat, Dnull, nsim_boot)
                        out <- rbind(out,
                                     data.table(
                                         Null = paste0(Dnull$name, "(",
                                                       paste(Dnull$nullpar,
                                                             collapse = ","),
                                                       ")"),
                                         Sample_size = l,
                                         Alternative = paste0(Dalt$name, "(",
                                                              paste(thispar,
                                                                    collapse = ","),
                                                              ")"),
                                         KS = tests$KS,
                                         AD = tests$AD,
                                         CvM = tests$CvM,
                                         VS = tests$VS,
                                         E = tests$E))
                    }
                }
            }
        }
    }
    out
}

out <- sim(design, 250, 250)

average.pow <- out[, .(KS = mean(KS < 0.1),
                       AD = mean(AD < 0.1),
                       CvM = mean(CvM < 0.1),
                       VS = mean(VS < 0.1),
                       E = mean(E < 0.1)),
                   by = list(Null, Sample_size, Alternative)]

average.pow <- melt(average.pow,
                    measure.vars = c("KS", "AD", "CvM", "VS", "E"),
                    variable.name = "Test",
                    value.name = "Power")

ggplot(average.pow[grepl("Student", Alternative), ],
       aes(x = as.factor(Sample_size), y = Power, group = Test, color = Test)) +
    geom_point() +
    geom_line() +
    ggtitle(paste("Null: ", average.pow[1, 1]), "Power Versus:") +
    facet_wrap(vars(Alternative)) +
    xlab("")

average.pow[, unique(Alternative)]
