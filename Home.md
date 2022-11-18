# Excrcise: claculate tree likelihood

Try coding your own Likelihood algorithm that calculates likelihood of a
state pattern given: (1) tree, (2) rate matrix with specified
parameters, and (3) specified initial vector of probabilities at tree
root. Make this algorithm working for a 3-taxon tree. Your toy algorithm
should work like the Felsentein’s pruning algorithm from today’s
lecture. Use binary characters for brevity.

Before, coding the Ln algorithm, simulate a tree and note the main data
structures that store the tree topology and branch lengths

``` r
# install packages if you do not have them
library(ape)
library(phytools)
```

    ## Loading required package: maps

``` r
library (expm)
```

    ## Loading required package: Matrix

    ## 
    ## Attaching package: 'expm'

    ## The following object is masked from 'package:Matrix':
    ## 
    ##     expm

    ## The following object is masked from 'package:ape':
    ## 
    ##     balance

``` r
set.seed(100)
tr <- read.tree("3_taxon.tree")
# now plot
plot(tr)
nodelabels() # blue
edgelabels() # green
tiplabels()  # yellow
```

![](Ln_estimation_files/figure-markdown_github/unnamed-chunk-2-1.png)

Let’s imagine that our taxa at tips (t1, t2, t3) have the following
character states (we use a binary character)

``` r
data <- c(2,1,2)
names(data) <- c('t1', 't2', 't3')
data
```

    ## t1 t2 t3 
    ##  2  1  2

You will need these data objects for constructing your algorithm
*tr$edge*, *tr$edge.length*

``` r
# tree topology
tr$edge
```

    ##      [,1] [,2]
    ## [1,]    4    1
    ## [2,]    4    5
    ## [3,]    5    2
    ## [4,]    5    3

``` r
# branch lengths
tr$edge.length
```

    ## [1] 1.0000000 0.5740947 0.4259053 0.4259053

# Answer to the Exercise: Calculating Likelihood on tree

See the slides for Felsentein’s pruning algorithm.

The general steps of the algorithm are as follows:

1.  Initialize *Q* matrix and *π* (initial vector at the tree root)
2.  Recode data at tips as probabilities
3.  Calculate conditional likelihoods *L*<sub>*c*</sub> at each node by
    traversing the tree from tips to roots.
    -   For two branches – left and right (*b*<sub>*l*</sub> and
        *b*<sub>*r*</sub>) – and their corresponding tip probabilities
        (*T*<sub>*l*</sub>, *T*<sub>*r*</sub>, both column vectors), the
        conditional likelihood is
        *L*<sub>*c*</sub> = *e*<sup>*Q**b*<sub>*l*</sub></sup>*T*<sub>*l*</sub> \* *e*<sup>*Q**b*<sub>*r*</sub></sup>*T*<sub>*r*</sub>.
    -   Since R does not have inbuilt functionality for column vectors,
        *T*<sub>*l*</sub>, *T*<sub>*r*</sub> can be treated as row
        vectors through the following conversion
        *L*<sub>*c*</sub> = *T*<sub>*l*</sub>(*e*<sup>*Q**b*<sub>*l*</sub></sup>)<sup>**T**</sup> \* *T*<sub>*r*</sub>(*e*<sup>*Q**b*<sub>*r*</sub></sup>)<sup>**T**</sup>,
        where <sup>**T**</sup> is a matrix transpose
4.  Upon reaching root, the tree likelihood is
    *L* = *s**u**m*(*L*<sub>*c*</sub>*π*)

#### 1. Initializing Q and pi

``` r
Q <- matrix(
  c(
    -0.1, 0.1,
    0.1, -0.1
    ), 2,2, byrow = T)

pi=c(0.5, 0.5)
Q
```

    ##      [,1] [,2]
    ## [1,] -0.1  0.1
    ## [2,]  0.1 -0.1

``` r
pi
```

    ## [1] 0.5 0.5

#### 2. Recoding data at tips as probabilities

We represent the tip probability vectors as matrix where each row is an
obervation at the tip

``` r
data.probs <- matrix(c(
  0,1,
  1,0,
  0,1
  ), 3,2,byrow=T
)
rownames(data.probs) <- c('t1', 't2', 't3')
print(data)
```

    ## t1 t2 t3 
    ##  2  1  2

``` r
cat("----\n")
```

    ## ----

``` r
print(data.probs)
```

    ##    [,1] [,2]
    ## t1    0    1
    ## t2    1    0
    ## t3    0    1

#### 3. Calculating conditional likelihoods

``` r
# Let's plot a tree to see its structure that is encoded on the objects tr$edge and tr$edge.length
plot(tr)
nodelabels()
edgelabels()
tiplabels()
```

![](Ln_estimation_files/figure-markdown_github/unnamed-chunk-7-1.png)

``` r
# tree topology
tr$edge
```

    ##      [,1] [,2]
    ## [1,]    4    1
    ## [2,]    4    5
    ## [3,]    5    2
    ## [4,]    5    3

``` r
# branch lengths
tr$edge.length
```

    ## [1] 1.0000000 0.5740947 0.4259053 0.4259053

## Node 5

First we calculate Lc for node 5 with tips t3 and t2

``` r
# get ids of two branches node5 -> t3 and node5 -> t2 in tr$edge object (they are 3 and 2)
brs=which(tr$edge[,1]==5)

# get branch lengths for those branches
br.len=tr$edge.length[brs]

# calculate conditional likelihood using matrix exponential expm(), and matrix multiplication %*%
L5=data.probs[3,] %*% t(expm(Q*br.len[1]))*(data.probs[2,]%*%t(expm(Q*br.len[2])))
print(L5)
```

    ##            [,1]       [,2]
    ## [1,] 0.03916016 0.03916016

## Root

Now we calculate root likelihood (node4)

``` r
# get ids of two branches node4 -> t1 and node4 -> node5 
brs=which(tr$edge[,1]==4)
# get branch lengths for those branches
br.len=tr$edge.length[brs]
print(br.len)
```

    ## [1] 1.0000000 0.5740947

``` r
# calculate conditional likelihood at root using matrix exponential expm(), and matrix multiplication %*%
Lr=(data.probs[1,]%*%t(expm(Q*br.len[1])))*(L5 %*% t(expm(Q*br.len[2])))
print(Lr)
```

    ##             [,1]      [,2]
    ## [1,] 0.003549267 0.0356109

#### 4. Calculating tree likelihood

``` r
L=sum(Lr*pi)

# likelihood and Log likelihood of the tree
print(L)
```

    ## [1] 0.01958008

``` r
print(log(L))
```

    ## [1] -3.933242

``` r
#tr<-pbtree(n=3, scale=1, b=1, d=0)
```

