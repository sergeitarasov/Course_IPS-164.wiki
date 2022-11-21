This tutorial offers two exercises dealing with ancestral state
reconstruction and model comparison.

Install the required R packages if needed.

``` r
# install.packages(c("corHMM", "phytools")
library("corHMM")
library("phytools")
```

# Exercise 1. Model Selection and Ancestral State Reconstruction

**Aim:** Reconstruct *ancestral states* (ANS) of character evolution.
Compare models using statistical modeling selection criteria (e.g.,
AIC).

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
rate matrix, and data (=character). The inference returns rates of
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
    ## Counts:  145 55  
    ## Initializing... 
    ## Finished. Beginning thorough search... 
    ## Finished. Inferring ancestral states using marginal reconstruction.

``` r
# infered rate matrix
print(Recon_Q.Sim)
```

    ## 
    ## Fit
    ##       -lnL      AIC     AICc ntax
    ##  -123.8196 249.6391 249.6593  200
    ## 
    ## Rates
    ##            1          2
    ## 1         NA 0.02786326
    ## 2 0.02786326         NA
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
    ## Counts:  145 55  
    ## Initializing... 
    ## Finished. Beginning thorough search... 
    ## Finished. Inferring ancestral states using marginal reconstruction.

``` r
# infered rate matrix
print(Recon_Q.Asim)
```

    ## 
    ## Fit
    ##       -lnL      AIC     AICc ntax
    ##  -109.9557 223.9113 223.9722  200
    ## 
    ## Rates
    ##          1          2
    ## 1       NA 0.04481643
    ## 2 0.118835         NA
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
print(Recon_Q.Sim)
```

    ## 
    ## Fit
    ##       -lnL      AIC     AICc ntax
    ##  -123.8196 249.6391 249.6593  200
    ## 
    ## Rates
    ##            1          2
    ## 1         NA 0.02786326
    ## 2 0.02786326         NA
    ## 
    ## Arrived at a reliable solution

``` r
print(Recon_Q.Asim)
```

    ## 
    ## Fit
    ##       -lnL      AIC     AICc ntax
    ##  -109.9557 223.9113 223.9722  200
    ## 
    ## Rates
    ##          1          2
    ## 1       NA 0.04481643
    ## 2 0.118835         NA
    ## 
    ## Arrived at a reliable solution

``` r
# AIC is here
print(Recon_Q.Sim$AIC)
```

    ## [1] 249.6391

``` r
# delta AIC
print(Recon_Q.Sim$AIC-Recon_Q.Asim$AIC)
```

    ## [1] 25.7278

## Answer the Questions:

1.  Which model performs better, `M0` or `M1`?
2.  Does model choice affect the reconstructed state probabilities? How
    we can assess it?
3.  Run the same simulations with varying number of tips, for example,
    pbtree(n=10, …), pbtree(n=500, …), etc. How does number of data
    points affect the inference?

------------------------------------------------------------------------

# Exercise 2. Testing Correlated Character Evolution

**Aim:** Testing if two characters are subject to correlated using AIC.

**Instruction:** 1. Simulate tree. 2. Simulate character evolution on
the tree under the correlated model `M0`. 3. Fit two models to data
(`M0`: correlated and `M1`: uncorrelated). 4. Compare models using AIC.

For this exercise you need to source some precooked functions from the
file `SMM_functions.R`; they are used for constructing amalgamated rate
matrices. Copy this file from GitHub ([this
link](https://github.com/sergeitarasov/Course_IPS-164/tree/main/Day_2-Ancestral_Recon)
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
    ## Counts:  21  21  44  14  
    ## Initializing... 
    ## Finished. Beginning thorough search... 
    ## Finished. Inferring ancestral states using marginal reconstruction.

``` r
# correlated matrix
out.corr <- rayDISC(sim.h, taxa, rate.mat=M.corr, node.states="marginal", model="ARD", root.p="maddfitz")
```

    ## State distribution in data:
    ## States:  1   2   3   4   
    ## Counts:  21  21  44  14  
    ## Initializing... 
    ## Finished. Beginning thorough search... 
    ## Finished. Inferring ancestral states using marginal reconstruction.

## 4. Compare models using AIC.

``` r
# our results
print(out.equal)
```

    ## 
    ## Fit
    ##       -lnL      AIC     AICc ntax
    ##  -138.6294 279.2589 279.2997  100
    ## 
    ## Rates
    ##          1        2        3        4
    ## 1       NA 51.88163 51.88163       NA
    ## 2 51.88163       NA       NA 51.88163
    ## 3 51.88163       NA       NA 51.88163
    ## 4       NA 51.88163 51.88163       NA
    ## 
    ## Arrived at a reliable solution 
    ## 
    ## There were differences between the tree and matrix; see message.data and/or message.tree attribute of this rayDISC object for details.

``` r
print(out.corr)
```

    ## 
    ## Fit
    ##      -lnL     AIC     AICc ntax
    ##  -134.977 273.954 274.0777  100
    ## 
    ## Rates
    ##          1        2        3        4
    ## 1       NA 93.14439 93.14439       NA
    ## 2 93.14439       NA       NA 45.48767
    ## 3 93.14439       NA       NA 45.48767
    ## 4       NA 93.14439 93.14439       NA
    ## 
    ## Arrived at a reliable solution 
    ## 
    ## There were differences between the tree and matrix; see message.data and/or message.tree attribute of this rayDISC object for details.

``` r
# delta AIC
print(out.equal$AIC-out.corr$AIC)
```

    ## [1] 5.304862

## Answer the Questions:

1.  Which model is favored by AIC: the uncorrelated or correlated one?
2.  What are the differences between the correlated and uncorrelated
    models? Hint, compare the structure of Q matrix.
3.  Do you know any real life cases where evolution of discrete traits
    might be correlated?
