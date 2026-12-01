# Self-contained mixed discrete/continuous DAG; no downloads or saved data.
set.seed(20261130)
n <- 1000L
G <- factor(sample(c('-1','1'),n,replace=TRUE))
X1 <- 0.5*as.numeric(as.character(G)) + rnorm(n)
X2 <- 0.7*X1 + rnorm(n)
Y <- 0.3*as.numeric(as.character(G)) + 0.8*X1 + 0.4*X2 + rnorm(n)
D <- data.frame(G=G,X1=X1,X2=X2,Y=Y)
dag <- bnlearn::model2network('[G][X1|G][X2|X1][Y|G:X1:X2]')
fit <- bnlearn::bn.fit(dag,D,method='mle-cg')

cat('\n=== Toy inverse reasoning: genotype G=1 ===\n')
answer <- inverse_reasoning(fit,dag,target='Y',threshold=0.75,
    candidates=c('X1','X2'),genotype=c(G='1'),max_subset=2,radius=2)
print(answer$best)
print(answer$ranking)
cat(sprintf('Baseline target probability: %.4f\n',answer$baseline_probability))

cat('\n=== Same network: genotype G=-1 ===\n')
answer2 <- inverse_reasoning(fit,dag,target='Y',threshold=0.75,
    candidates=c('X1','X2'),genotype=c(G='-1'),max_subset=2,radius=2)
print(answer2$best)

# Demonstrate a shared reference region as in the yeast application:
shared <- inverse_reasoning(fit,dag,target='Y',threshold=0.75,
    candidates=c('X1','X2'),genotype=c(G='1'),max_subset=2,radius=1.5,
    reference_mean=colMeans(D[,c('X1','X2','Y')]),
    reference_cov=stats::cov(D[,c('X1','X2','Y')]))
cat('\n=== Shared reference region ===\n'); print(shared$best)
