devtools::load_all('~/projects/energyGOF/')
library(data.table)
library(goftest)
library(vsgoftest)
library(VGAM) # for dlaplace (must load after vsgoftest)
options(error = recover)
library(ggplot2)
theme_set(theme_bw(base_size = 16))
library(RColorBrewer)

design_real <- list(
    ## TODO: Asym Laplace
    Normal = list(
        name = "Normal",
        type = "real",
        nullp = TRUE,
        nullpar = c(mean = 0, sd = 1),
        sampler = "rnorm",
        densfun = "dnorm",
        cdf = "pnorm",
        par = expand.grid(
            mean = seq(-1, 1, 1),
            sd = seq(1, 3, 1))
    ),
    Laplace = list(
        name = "Laplace",
        type = "real",
        nullp = TRUE,
        nullpar = c(location = 0, scale = 1),
        sampler = "rlaplace",
        densfun = "dlaplace",
        cdf = "plaplace",
        par = expand.grid(
            location = seq(-1, 1, 1),
            scale = seq(1, 3, 1))
    ),
    Cauchy = list(
        name = "Cauchy",
        type = "real",
        nullp = TRUE,
        nullpar = c(location = 0, scale = 1),
        sampler = "rcauchy",
        densfun = "dcauchy",
        cdf = "pcauchy",
        par = expand.grid(
            location = seq(-1, 1, 1),
            scale = seq(1, 3, 1))
    ),
    T = list(
        name = "Student's T",
        type = "real",
        nullp = FALSE,
        sampler = "rt",
        densfun = "dt",
        cdf = "pt",
        par = expand.grid(
            df = seq(1, 20, 5))
    )
)

design_positive <- list(
    Exponential = list(
        name = "Exponential",
        type = "positive",
        nullp = TRUE,
        nullpar = c(rate = 1),
        sampler = "rexp",
        densfun = "dexp",
        cdf = "pexp",
        par = expand.grid(
            rate = seq(0.5, 3, .5))
    ),
    Lognormal = list(
        name = "Lognormal",
        type = "positive",
        nullp = TRUE,
        nullpar = c(meanlog = 0, sdlog = 1)
        sampler = "rlnorm",
        densfun = "dlnorm",
        cdf = "plnorm",
        par = expand.grid(
            meanlog = seq(0.5, 3, .5),
            sdlog = seq(1, 3, 1))
    ),
    ## half-normal
    ## gamma
    ## weibull
    ## inverse gaussian
    ## chisq
    ## F
    ## Pareto
    )

design_interval <- list()

design_integer <- list()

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
                           B = nsim_boot))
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
         VS = ifelse(is.na(VS), NA, VS$p.value),
         E = E$p.value)
}

sim <- function(design, nsim_mc, nsim_boot) {
    out <- data.table(Null = character(),
                      Sample_size = numeric(),
                      Alternative = character(),
                      Altpar1 = numeric(),
                      Altpar1_name = character(),
                      Altpar2 = numeric(),
                      Altpar2_name = character(),
                      KS = numeric(),
                      AD = numeric(),
                      CvM = numeric(),
                      VS = numeric(),
                      E = numeric())
    ## For each null distribution...
    for (i in seq_along(design)) {
        Dnull <- design[[i]]
        if (!Dnull$nullp) next
        ## For each alternative distribution...
        for (j in seq_along(design)) {
            Dalt <- design[[j]]
            print(paste("Null:", Dnull$name, ",",
                        "Alternative:", Dalt$name))
            if (Dnull$type != Dalt$type) next
            ## For each parameter set in each distribution...
            for (k in seq_len(nrow(Dalt$par))) {
                ## For each Monte Carlo Rep...
                print(paste("k loop:", k, "/", nrow(Dalt$par)))
                start.time <- Sys.time()
                for (l in c(5, 10, 15, 20)) {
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
                                         Alternative = Dalt$name,
                                         Altpar1 = thispar[1],
                                         Altpar1_name = names(Dalt$par)[1],
                                         Altpar2 = ifelse(is.na(thispar[2]),
                                                          NA,
                                                          thispar[2]),
                                         Altpar2_name = ifelse(is.na(thispar[2]),
                                                               NA,
                                                               names(Dalt$par)[2]),
                                         KS = tests$KS,
                                         AD = tests$AD,
                                         CvM = tests$CvM,
                                         VS = tests$VS,
                                         E = tests$E))
                    }
                }
            }
            end.time <- Sys.time()
            time.taken <- end.time - start.time
            print(paste(time.taken, "(", nrow(Dalt$par) * 4 * nsim_mc, "simulations)"))
        }
    }
    out
}

out <- sim(design_real,
           nsim_mc = 100,
           nsim_boot = 100)

saveRDS(out, "out.rds")

## Alpha = .1
average.pow <- out[, .(KS = mean(KS < 0.1),
                       AD = mean(AD < 0.1),
                       CvM = mean(CvM < 0.1),
                       VS = mean(VS < 0.1),
                       E = mean(E < 0.1)),
                   by = list(Null,
                             Sample_size,
                             Alternative,
                             Altpar1,
                             Altpar1_name,
                             Altpar2,
                             Altpar2_name)]

average.pow[, Altpar1_label := paste0(Altpar1_name, ": ", Altpar1)]
average.pow[, Altpar2_label := paste0(Altpar2_name, ": ", Altpar2)]

average.pow <- melt(average.pow,
                    measure.vars = c("KS", "AD", "CvM", "VS", "E"),
                    variable.name = "Test",
                    value.name = "Power")

plot_dat <- function(dat, null, alt) {
    ggplot(dat[grepl(alt, Alternative),
               ][grepl(null, Null)],
           aes(x = as.factor(Sample_size), y = Power,
               group = Test, color = Test)) +
        geom_line() +
        ggtitle(paste("Null: ", null),
                paste("Power Versus:", alt)) +
        facet_grid(vars(Altpar1_label), vars(Altpar2_label)) +
        theme(legend.position="top") +
        xlab("")
}

plot_dat(average.pow, "Normal", "Normal")
plot_dat(average.pow, "Normal", "Student")
plot_dat(average.pow, "Normal", "Cauchy")
plot_dat(average.pow, "Normal", "Laplace")

plot_dat(average.pow, "Laplace", "Laplace")
plot_dat(average.pow, "Laplace", "Normal")
plot_dat(average.pow, "Laplace", "Cauchy")
plot_dat(average.pow, "Laplace", "Student")
