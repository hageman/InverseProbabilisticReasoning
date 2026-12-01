# Run with source('tests/test_core.R') from project root, after installing bnlearn.
source('R/conditional_moments.R');source('R/graphical_screening.R')
source('R/optimize_evidence.R');source('R/inverse_reasoning.R')
set.seed(333)
G <- factor(rep(c('-1','1'),each=200L))
X1 <- rnorm(400L,mean=as.numeric(as.character(G)))
X2 <- 0.6*X1+rnorm(400L)
Y <- 0.9*X1+0.5*X2+rnorm(400L)
D <- data.frame(G,X1,X2,Y)
dag <- bnlearn::model2network('[G][X1|G][X2|X1][Y|X1:X2]')
fit <- bnlearn::bn.fit(dag,D,method='mle-cg')
res <- inverse_reasoning(fit,dag,'Y',0.75,c('X1','X2'),c(G='1'),2,2)
stopifnot(nrow(res$ranking)==3L,all(res$ranking$distance_squared<=4+1e-6))
stopifnot(res$best$optimized_probability>=res$baseline_probability-1e-10)

# Independent grid check for single-variable closed form.
mom <- conditional_moments(fit,dag,c(G='1'))
sol <- optimize_evidence(mom,'Y','X1',0.75,2)
c0 <- mom$mu['X1'];s0 <- sqrt(mom$Sigma['X1','X1'])
xs <- seq(c0-2*s0,c0+2*s0,length.out=1001L)
beta <- mom$Sigma['X1','Y']/mom$Sigma['X1','X1']
sdY <- sqrt(mom$Sigma['Y','Y']-mom$Sigma['X1','Y']*beta)
pg <- pnorm((mom$mu['Y']+beta*(xs-c0)-0.75)/sdY)
stopifnot(sol$probability>=max(pg)-1e-9)

# D-separated candidate screening: Z is an independent root.
dag2 <- bnlearn::model2network('[G][Z][X1|G][Y|X1]')
stopifnot(isTRUE(bnlearn::dsep(dag2,'Z','Y','G')))
s <- screen_evidence(dag2,'Y',c('Z','X1'),'G',2)
stopifnot(s$eligible_single==1L,length(s$sets)==2L)
cat('All basic checks passed.\n')
