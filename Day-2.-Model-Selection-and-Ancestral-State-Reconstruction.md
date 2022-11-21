This tutorial offers two Exercises that demonstrate ancestral state
reconstruction and model comparison.

To run the exercise you need to have [R](https://www.r-project.org/) and
[RStudio](https://www.rstudio.com/) preinstalled. Also, instal the
required packages by running the following code from within Rstudio:

``` r
# install.packages(c("corHMM", "phytools")
library("corHMM")
```

    ## Loading required package: ape

    ## Loading required package: nloptr

    ## Loading required package: GenSA

``` r
library("phytools")
```

    ## Loading required package: maps

# Exercise 1. Model Selection and Ancestral State Reconstruction

**Aim:** Reconstruct *ancestral states* (ANS) of character evolution.
Compare models using statistical modeling selection criteria (AIC).

**Instruction:** 1. Simulate tree. 2. Simulate character evolution on
the tree under `M0` (asymmetric model). 3. Fit two models to data (`M0`:
asymmetric and `M1`: symmetric). Reconstruct ancestral states. 4.
Compare models using AIC.

## 1. Simulate tree

Simulate tree using pure birth process

``` r
tree<-pbtree(n=200, scale=100, b=1, d=0)
plot(tree)
```

![](ANCE_Recon_files/figure-markdown_github/unnamed-chunk-3-1.png)

## 2. Simulate character evolution on the tree under asymmetric model.

For simulation character evolution you need a tree and rate matrix Q.

``` r
# make rate matrix Q
Q <- matrix(
  c(
    -0.03, 0.03,
    0.1, -0.1
    ), 2,2, byrow = T)
Q
```

    ##       [,1]  [,2]
    ## [1,] -0.03  0.03
    ## [2,]  0.10 -0.10

Simulate character evolution on tree using Q and plot it.

``` r
hist <- sim.history(tree, Q, nsim=1)
```

    ## Note - the rate of substitution from i->j should be given by Q[j,i].
    ## Detecting that rows, not columns, of Q sum to zero :
    ## Transposing Q for internal calculations.
    ## Done simulation(s).

``` r
plot(hist)
```

    ## no colors provided. using the following legend:
    ##       1       2 
    ## "black"   "red"

![](ANCE_Recon_files/figure-markdown_github/unnamed-chunk-5-1.png)

## 3. Fit two models to data. Reconstruct ancestral states.

For running inference one needs a tree, pre-specified parametrization of
rate matrix, and data (=characyter). The inference returns rates of
character evolution (Q) and character state probabilities at tree nodes.

## Inference using Symmetrical Model `M1`

``` r
# one-rate symmetrical model
Q.Sym <- matrix(
  c(
    NA, 1,
    1, NA
  ), 2,2, byrow = T)
Q.Sym
```

    ##      [,1] [,2]
    ## [1,]   NA    1
    ## [2,]    1   NA

``` r
# Inference
taxa <- cbind(hist$tip.label, hist$states)
Recon_Q.Sim <- rayDISC(hist, taxa, rate.mat=Q.Sym, node.states="marginal", 
        model="ARD", root.p="maddfitz")
```

    ## State distribution in data:
    ## States:  1   2   
    ## Counts:  155 45  
    ## Initializing... 
    ## Finished. Beginning thorough search... 
    ## Finished. Inferring ancestral states using marginal reconstruction.

``` r
# infered rate matrix
Recon_Q.Sim
```

    ## 
    ## Fit
    ##       -lnL      AIC     AICc ntax
    ##  -121.9046 245.8092 245.8294  200
    ## 
    ## Rates
    ##            1          2
    ## 1         NA 0.01489336
    ## 2 0.01489336         NA
    ## 
    ## Arrived at a reliable solution

Plot ANS

``` r
plotRECON(tree, Recon_Q.Sim$states, piecolors=c('black', 'red'), title="1-rate Model")
```

![](ANCE_Recon_files/figure-markdown_github/unnamed-chunk-7-1.png)

## Inference using Asymmetrical Model (`M0`)

``` r
# 2-rate symmetrical model
Q.Asym <- matrix(
  c(
    NA, 1,
    2, NA
  ), 2,2, byrow = T)
Q.Asym
```

    ##      [,1] [,2]
    ## [1,]   NA    1
    ## [2,]    2   NA

``` r
# Inference
taxa <- cbind(hist$tip.label, hist$states)
Recon_Q.Asim <- rayDISC(hist, taxa, rate.mat=Q.Asym, node.states="marginal", 
                       model="ARD", root.p="maddfitz")
```

    ## State distribution in data:
    ## States:  1   2   
    ## Counts:  155 45  
    ## Initializing... 
    ## Finished. Beginning thorough search... 
    ## Finished. Inferring ancestral states using marginal reconstruction.

``` r
# infered rate matrix
Recon_Q.Asim
```

    ## 
    ## Fit
    ##       -lnL      AIC    AICc ntax
    ##  -102.6756 209.3511 209.412  200
    ## 
    ## Rates
    ##           1          2
    ## 1        NA 0.04264674
    ## 2 0.1461781         NA
    ## 
    ## Arrived at a reliable solution

``` r
# plot ANS
plotRECON(tree, Recon_Q.Asim$states, piecolors=c('black', 'red'), title="1-rate Model")
```

![](ANCE_Recon_files/figure-markdown_github/unnamed-chunk-8-1.png)

## 4. Compare models using AIC.

``` r
# this objects contain all necessary info
Recon_Q.Sim
```

    ## 
    ## Fit
    ##       -lnL      AIC     AICc ntax
    ##  -121.9046 245.8092 245.8294  200
    ## 
    ## Rates
    ##            1          2
    ## 1         NA 0.01489336
    ## 2 0.01489336         NA
    ## 
    ## Arrived at a reliable solution

``` r
Recon_Q.Asim
```

    ## 
    ## Fit
    ##       -lnL      AIC    AICc ntax
    ##  -102.6756 209.3511 209.412  200
    ## 
    ## Rates
    ##           1          2
    ## 1        NA 0.04264674
    ## 2 0.1461781         NA
    ## 
    ## Arrived at a reliable solution

``` r
# AIC is here
Recon_Q.Sim$AIC
```

    ## [1] 245.8092

``` r
# delta AIC
Recon_Q.Sim$AIC-Recon_Q.Asim$AIC
```

    ## [1] 36.45806

## Ex. 1: Answer the Questions

1.  Which model performs better, `M0` or `M1`?
2.  Does model choice affect the reconstructed state probabilities? How
    we can assess it?
3.  Run the same simulations with varying number of tips, for example,
    pbtree(n=10, …), pbtree(n=500, …), …. How does number of data points
    affect inference?

------------------------------------------------------------------------

# Exercise 2. Testing Correlated Character Evolution

**Aim:** Testing if two characters are subject to correlated using AIC.

**Instruction:** 1. Simulate tree. 2. Simulate character evolution on
the tree under the correlated model `M0`. 3. Fit two models to data
(`M0`: correlated and `M1`: uncorrelated). 4. Compare models using AIC.

For this exercise you need to source some precooked functions from the
file `SMM_functions.R`; they are used for constructing amalgamated reate
matrices. Copy this file from GitHub ([this
link](https://github.com/sergeitarasov/ForBio-Course_2021/tree/main/R/Ex_1-2))
to you working directory and execute the code below.

``` r
# useful functions 
source("SMM_functions.R")
```

## 1. Simulate character evolution on the tree under the correlated model `M0`.

Let’s make a correlated character where tail color evolution is
correlated with tail shape (long, short)

``` r
# initialize shape character
char.state<-c("L", "S")
rate.param<-c(0.1, 0.1)
TL<-init_char_matrix(char.state, rate.param, diag.as=0)
diag(TL)<-rate.param*-1
TL
```

    ##      L    S
    ## L -0.1  0.1
    ## S  0.1 -0.1

``` r
# initialize color character
char.state<-c("r", "b")
rate.param<-c(0.1, 0.1)
COL<-init_char_matrix(char.state, rate.param, diag.as=0)
diag(COL)<-rate.param*-1
COL
```

    ##      r    b
    ## r -0.1  0.1
    ## b  0.1 -0.1

``` r
# amalgamate two characters
Q.ind<-comb2matrices(TL, COL, controlling.state=2, name.sep="", diag.as="")
Q.ind
```

    ##      Lr   Lb   Sr   Sb
    ## Lr -0.1  0.0  0.1  0.0
    ## Lb  0.0 -0.1  0.0  0.1
    ## Sr  0.1  0.0 -0.2  0.1
    ## Sb  0.0  0.1  0.1 -0.2

``` r
# make the character correlated
Q.cor <- Q.ind
Q.cor[2,4] <- 0.3
Q.cor[3,4] <- 0.3
diag(Q.cor) <- 0
diag(Q.cor) <- -rowSums(Q.cor)
Q.cor
```

    ##      Lr   Lb   Sr   Sb
    ## Lr -0.1  0.0  0.1  0.0
    ## Lb  0.0 -0.3  0.0  0.3
    ## Sr  0.1  0.0 -0.4  0.3
    ## Sb  0.0  0.1  0.1 -0.2

## 2. Simulate tree.

``` r
tree<-pbtree(n=100, scale=200)
sim.h<-sim.history(tree, Q.cor, nsim=1, anc=setNames(c(1, 0, 0, 0), colnames(Q.cor) ) )
```

    ## Note - the rate of substitution from i->j should be given by Q[j,i].
    ## Detecting that rows, not columns, of Q sum to zero :
    ## Transposing Q for internal calculations.
    ## Done simulation(s).

``` r
plot(sim.h)
```

    ## no colors provided. using the following legend:
    ##       Lb       Lr       Sb       Sr 
    ##  "black"    "red" "green3"   "blue"

![](ANCE_Recon_files/figure-markdown_github/unnamed-chunk-12-1.png)

## 3. Fit two models to data (`M0`: correlated and `M1`: uncorrelated).

Let’s first construct rate matrices that we will use for the ML
inference

``` r
# matrix template for inference
char.state<-c("T", "C")
rate.param<-c(1, 1)
TL<-init_char_matrix(char.state, rate.param, diag.as=0)

char.state<-c("r", "b")
rate.param<-c(1, 1)
COL<-init_char_matrix(char.state, rate.param, diag.as=0)

# uncorrelated matrix
M.equal<-comb2matrices(TL, COL,  name.sep="", diag.as="", non.rate.as=NA)
M.equal
```

    ##    Tr Tb Cr Cb
    ## Tr NA  1  1 NA
    ## Tb  1 NA NA  1
    ## Cr  1 NA NA  1
    ## Cb NA  1  1 NA

``` r
# correlated matrix
M.corr <- M.equal
M.corr[2,4] <- 2
M.corr[3,4] <- 2
M.corr
```

    ##    Tr Tb Cr Cb
    ## Tr NA  1  1 NA
    ## Tb  1 NA NA  2
    ## Cr  1 NA NA  2
    ## Cb NA  1  1 NA

### ML Inference

``` r
# uncorrelated matrix
taxa <- cbind(hist$tip.label, sim.h$states)
out.equal <- rayDISC(sim.h, taxa, rate.mat=M.equal, node.states="marginal", model="ARD", root.p="maddfitz")
```

    ## State distribution in data:
    ## States:  1   2   3   4   
    ## Counts:  22  23  37  18  
    ## Initializing... 
    ## Finished. Beginning thorough search... 
    ## Finished. Inferring ancestral states using marginal reconstruction.

``` r
# correlated matrix
out.corr <- rayDISC(sim.h, taxa, rate.mat=M.corr, node.states="marginal", model="ARD", root.p="maddfitz")
```

    ## State distribution in data:
    ## States:  1   2   3   4   
    ## Counts:  22  23  37  18  
    ## Initializing... 
    ## Finished. Beginning thorough search... 
    ## Finished. Inferring ancestral states using marginal reconstruction.

## 4. Compare models using AIC.

``` r
# our results
out.equal
```

    ## 
    ## Fit
    ##      -lnL      AIC     AICc ntax
    ##  -138.238 278.4759 278.5167  100
    ## 
    ## Rates
    ##          1        2        3        4
    ## 1       NA 1.203671 1.203671       NA
    ## 2 1.203671       NA       NA 1.203671
    ## 3 1.203671       NA       NA 1.203671
    ## 4       NA 1.203671 1.203671       NA
    ## 
    ## Arrived at a reliable solution 
    ## 
    ## There were differences between the tree and matrix; see message.data and/or message.tree attribute of this rayDISC object for details.

``` r
out.corr 
```

    ## 
    ## Fit
    ##       -lnL      AIC     AICc ntax
    ##  -136.6738 277.3476 277.4713  100
    ## 
    ## Rates
    ##          1        2        3         4
    ## 1       NA 1.275617 1.275617        NA
    ## 2 1.275617       NA       NA 0.8158796
    ## 3 1.275617       NA       NA 0.8158796
    ## 4       NA 1.275617 1.275617        NA
    ## 
    ## Arrived at a reliable solution 
    ## 
    ## There were differences between the tree and matrix; see message.data and/or message.tree attribute of this rayDISC object for details.

``` r
# delta AIC
out.equal$AIC-out.corr$AIC
```

    ## [1] 1.128299

## Ex. 2: Answer the Questions

1.  Which model is suggested by AIC: the uncorrelated or correlated one?
2.  What are the differences inn Q between correlated and uncorrelated
    models?
3.  Do you know any real life cases where evolution of discrete traits
    might be correlated?
