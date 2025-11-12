devtools::load_all("~/projects/energyGOF/")
library(data.table)
library(goftest)
library(statmod)
library(vsgoftest)
library(VGAM) # for dlaplace (must load after vsgoftest)
options(error = NULL)
library(ggplot2)
theme_set(theme_bw(base_size = 16))
library(RColorBrewer)
library(progress)

### Designs
design_real <- list(
    ## TODO: Asym Laplace
    Normal = list(
        name = "Normal",
        type = "real",
        nullp = TRUE,
        nullpar = c(mean = 0, sd = 1),
        sampler = rnorm,
        densfun = "dnorm",
        cdf = "pnorm",
        par = expand.grid(
            mean = seq(-1, 1, 1),
            sd = seq(1, 3, 1)
        )
    ),
    Laplace = list(
        name = "Laplace",
        type = "real",
        nullp = TRUE,
        nullpar = c(location = 0, scale = 1),
        sampler = VGAM::rlaplace,
        densfun = "dlaplace",
        cdf = "plaplace",
        par = expand.grid(
            location = seq(-1, 1, 1),
            scale = seq(1, 3, 1)
        )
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
            scale = seq(1, 3, 1)
        )
    ),
    T = list(
        name = "Student's T",
        type = "real",
        nullp = FALSE,
        sampler = "rt",
        densfun = "dt",
        cdf = "pt",
        par = expand.grid(
            df = seq(1, 20, 5)
        )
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
            rate = seq(0.5, 3, .5)
        )
    ),
    Lognormal = list(
        name = "Lognormal",
        type = "positive",
        nullp = TRUE,
        nullpar = c(meanlog = 0, sdlog = 1),
        sampler = "rlnorm",
        densfun = "dlnorm",
        cdf = "plnorm",
        par = expand.grid(
            meanlog = seq(0.5, 3, .5),
            sdlog = seq(1, 3, 1)
        )
    ),
    Halfnormal = list(
        name = "HalfNormal",
        type = "positive",
        nullp = TRUE,
        nullpar = c(scale = 1),
        sampler = function(n, scale) {
            abs(rnorm(n, 0, sd = scale))
        },
        densfun = "None",
        cdf = function(x, scale) {
            2 * pnorm(x, 0, scale) - 1
        },
        par = expand.grid(
            theta = seq(1, 3, 1)
        )
    ),
    Gamma = list(
        name = "Gamma",
        type = "positive",
        nullp = TRUE,
        nullpar = c(shape = 1, rate = 1),
        sampler = "rgamma",
        densfun = "dgamma",
        cdf = "pgamma",
        par = expand.grid(
            shape = seq(1, 3, 1),
            rate = seq(1, 3, 1)
        )
    ),
    Weibull = list(
        name = "Weibull",
        type = "positive",
        nullp = TRUE,
        nullpar = c(shape = 1, scale = 1),
        sampler = "rweibull",
        densfun = "dweibull",
        cdf = "pweibull",
        par = expand.grid(
            shape = seq(1, 3, 1),
            scale = seq(1, 3, 1)
        )
    ),
    InvGaussian = list(
        name = "InverseGaussian",
        type = "positive",
        nullp = TRUE,
        nullpar = c(mean = 1, shape = 1),
        sampler = "rinvgauss",
        densfun = "dinvgauss",
        cdf = "pinvgauss",
        par = expand.grid(
            mean = seq(1, 3, 1),
            shape = seq(1, 3, 1)
        )
    ),
    Chisq = list(
        name = "Chisq",
        type = "positive",
        nullp = TRUE,
        nullpar = c(df = 1),
        sampler = "rchisq",
        densfun = "dchisq",
        cdf = "pchisq",
        par = expand.grid(
            df = seq(1, 5, 1)
        )
    ),
    F = list(
        name = "F",
        type = "positive",
        nullp = TRUE,
        nullpar = c(df1 = 3, df2 = 3),
        sampler = "rf",
        densfun = "df",
        cdf = "pf",
        par = expand.grid(
            df1 = seq(1, 5, 1),
            df2 = seq(3, 6, 1)
        )
    )
    ## Pareto X > scale... Hmm
    ## Pareto = list(
    ##     name = "Pareto",
    ##     type = "positive",
    ##     nullp = TRUE,
    ##     nullpar = c(scale = 1, shape = 1),
    ##     sampler = "rparetoI",
    ##     densfun = "dparetoI",
    ##     cdf = function(q, scale, shape) {
    ##         ifelse(q > scale, 1 - (scale/q)^shape, 0)
    ##     },
    ##     par = expand.grid(
    ##         scale = seq(1, 3, 1),
    ##         shape = seq(1, 3, 1))
    ## )
)

design_interval <- list(
    Beta = list(
        name = "Beta",
        type = "interval",
        nullp = TRUE,
        nullpar = c(shape1 = 1, shape2 = 1),
        sampler = "rbeta",
        densfun = "dbeta",
        cdf = "pbeta",
        par = expand.grid(
            shape1 = seq(.5, 2, .5),
            shape2 = seq(.5, 2, .5)
        )
    )
)


design_binomial <- list(
    Binomial = list(
        name = "Binomial",
        type = "integer",
        nullp = TRUE,
        nullpar = c(prob = 0.5, size = 5),
        sampler = "rbinom",
        densfun = "dbinom",
        cdf = "pbinom",
        par = expand.grid(
            prob = seq(0.1, 0.9, .1),
            size = 5
        )
    )
)


design_integer <- list(
    Geometric = list(
        name = "Geometric",
        type = "integer",
        nullp = TRUE,
        nullpar = c(prob = 0.5),
        sampler = "rgeom",
        densfun = "dgeom",
        cdf = "pgeom",
        par = expand.grid(
            prob = seq(0.1, 0.9, .1)
        )
    ),
    NegativeBinomial = list(
        name = "Negative Binomial",
        type = "integer",
        nullp = FALSE,
        sampler = "rnbinom",
        densfun = "dnbinom",
        cdf = "pnbinom",
        par = expand.grid(
            prob = seq(0.1, 0.9, .1),
            size = seq(1, 10, 2)
        )
    ),
    Poisson = list(
        name = "Poisson",
        type = "integer",
        nullp = TRUE,
        nullpar = c(lambda = 1),
        sampler = "rpois",
        densfun = "dpois",
        cdf = "ppois",
        par = expand.grid(
            lambda = seq(.5, 5, .5)
        )
    )
)

### Sim Function
gof_test_simple <- function(x, Dnull, nsim_boot) {
    KS <- do.call(
        ks.test,
        c(
            list(
                x = x,
                y = Dnull$cdf
            ),
            Dnull$nullpar
        )
    )
    AD <- do.call(
        ad.test,
        c(
            list(
                x = x,
                null = Dnull$cdf,
                estimated = FALSE,
                nullname = Dnull$name
            ),
            Dnull$nullpar
        )
    )
    CvM <- do.call(
        cvm.test,
        c(
            list(
                x = x,
                null = Dnull$cdf,
                estimated = FALSE,
                nullname = Dnull$name
            ),
            Dnull$nullpar
        )
    )
    vsdist <- c(
        "dnorm", "dunif", "dlnorm", "dexp", "dgamma",
        "dweibull", "dpareto", "dlaplace", "dbeta"
    )
    if (Dnull$densfun %in% vsdist) {
        VS <- do.call(
            vs.test,
            list(
                x = x,
                densfun = Dnull$densfun,
                param = Dnull$nullpar,
                B = nsim_boot
            )
        )
    } else {
        VS <- NA
    }
    E <- do.call(
        egof.test,
        c(
            list(
                x = x,
                y = Dnull$name,
                nsim = nsim_boot
            ),
            Dnull$nullpar
        )
    )
    list(
        KS = KS$p.value,
        AD = AD$p.value,
        CvM = CvM$p.value,
        VS = ifelse(is.na(VS), NA, VS$p.value),
        E = E$p.value
    )
}


sim <- function(design, nsim_mc, nsim_boot) {
    sizes <- c(5, 10, 15, 20)
    out <- data.table(
        Null = character(),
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
        E = numeric()
    )
    ## For each null distribution...
    for (i in seq_along(design)) {
        Dnull <- design[[i]]
        if (!Dnull$nullp) next
        ## For each alternative distribution...
        for (j in seq_along(design)) {
            Dalt <- design[[j]]
            if (Dnull$type != Dalt$type) next
            ## For each parameter set in each distribution...
            for (k in seq_len(nrow(Dalt$par))) {
                ## For each Monte Carlo Rep...
                cat(
                    "I-loop:", i, "/", length(design), "\n",
                    "  J-loop:", j, "/", length(design), "\n",
                    "    K-loop:", k, "/", nrow(Dalt$par), "\n"
                )
                for (l in sizes) {
                    for (m in seq_len(nsim_mc)) {
                        thispar <- unlist(Dalt$par[k, ])
                        dat <- do.call(
                            Dalt$sampler,
                            c(
                                n = l,
                                as.list(thispar)
                            )
                        )
                        tests <- gof_test_simple(dat, Dnull, nsim_boot)
                        out <- rbind(
                            out,
                            data.table(
                                Null = paste0(
                                    Dnull$name, "(",
                                    paste(Dnull$nullpar,
                                        collapse = ","
                                    ),
                                    ")"
                                ),
                                Sample_size = l,
                                Alternative = Dalt$name,
                                Altpar1 = thispar[1],
                                Altpar1_name = names(Dalt$par)[1],
                                Altpar2 = ifelse(is.na(thispar[2]),
                                    NA,
                                    thispar[2]
                                ),
                                Altpar2_name = ifelse(is.na(thispar[2]),
                                    NA,
                                    names(Dalt$par)[2]
                                ),
                                KS = tests$KS,
                                AD = tests$AD,
                                CvM = tests$CvM,
                                VS = tests$VS,
                                E = tests$E
                            )
                        )
                    }
                }
            }
        }
    }
    out
}

### Sim Function

sim_set <- function(design, nsim_mc, nsim_boot, rerun = FALSE) {
    fname <- paste0("out/out_", deparse(substitute(design)), ".rds")
    if (rerun) {
        out <- sim(design,
                   nsim_mc = nsim_mc,
                   nsim_boot = nsim_boot
                   )
        saveRDS(out, fname)
    } else {
        if (file.exists(fname)) {
            out <- readRDS(fname)
        } else {
            out <- sim(design,
                       nsim_mc = nsim_mc,
                       nsim_boot = nsim_boot
                       )
            saveRDS(out, fname)
        }
    }
    out
}


out_bin <- sim_set(design_binomial, 100, 100, TRUE)

out_integer <- sim_set(design_integer, 100, 100, TRUE)

## Alpha = .1
avg_pow <- function(out) {
    average.pow <- out[, .(
        KS = mean(KS < 0.1),
        AD = mean(AD < 0.1),
        CvM = mean(CvM < 0.1),
        VS = mean(VS < 0.1),
        E = mean(E < 0.1)
    ),
    by = list(
        Null,
        Sample_size,
        Alternative,
        Altpar1,
        Altpar1_name,
        Altpar2,
        Altpar2_name
    )
    ]
    average.pow[, Altpar1_label := paste0(Altpar1_name, ": ", Altpar1)]
    average.pow[, Altpar2_label := paste0(Altpar2_name, ": ", Altpar2)]
    average.pow <- melt(average.pow,
        measure.vars = c("KS", "AD", "CvM", "VS", "E"),
        variable.name = "Test",
        value.name = "Power"
    )
    average.pow
}

avg_pow_bin <- avg_pow(out_bin)
avg_pow_integer <- avg_pow(out_integer)

plot_dat <- function(dat, null, alt) {
    ggplot(
        dat[grepl(alt, Alternative), ][grepl(null, Null)],
        aes(
            x = as.factor(Sample_size), y = Power,
            group = Test, color = Test
        )
    ) +
        geom_line() +
        ggtitle(
            paste("Null: ", null),
            paste("Power Versus:", alt)
        ) +
        facet_grid(vars(Altpar1_label), vars(Altpar2_label)) +
        theme(legend.position = "top") +
        xlab("")
}

plot_dat(avg_pow_bin, "Binomial", "Binomial")

plot_dat(average.pow, "Exponential", "Weibull")
plot_dat(average.pow, "Exponential", "Exponential")

plot_dat(average.pow, "Beta", "Beta")


plot_dat(average.pow, "Normal", "Normal")
plot_dat(average.pow, "Normal", "Student's T")
plot_dat(average.pow, "Normal", "Cauchy")
plot_dat(average.pow, "Normal", "Laplace")

plot_dat(average.pow, "Laplace", "Laplace")
plot_dat(average.pow, "Laplace", "Normal")
plot_dat(average.pow, "Laplace", "Cauchy")
plot_dat(average.pow, "Laplace", "Student's T")
