In this exercise we are coding Felsentein’s pruning algorithm for a
fixed tree. It calculates likelihood of a tree given: (1) tree, (2) rate
matrix with specified parameters, and (3) specified initial vector of
probabilities at tree root. We will make it working for a 3-taxon tree.
Next you will need to make it work for tree with five taxa.

Install the following packages if you do not have them.

``` r
library(ape)
library(phytools)
library (expm)
set.seed(100)
```

Let’s read the precooked tree.

``` r
tr <- read.tree("3_taxon.tree")
# now plot
plot(tr)
nodelabels() # blue
edgelabels() # green
tiplabels()  # yellow
```

![Tree](https://github.com/sergeitarasov/Course_IPS-164/blob/main/Ex_1-Likelihood_on_tree/tree-3taxa.png)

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
*tr$edge*, *tr$edge.length*.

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

# Felsentein’s pruning algorithm

See the slides describing the Felsentein’s pruning algorithm.

The general steps of the algorithm are as follows:

1.  Initialize *Q* matrix and *π* (initial vector at the tree root)
2.  Recode data at tips as probabilities
3.  Calculate conditional likelihoods *L*<sub>*c*</sub> at each node by
    traversing the tree from tips to root.
    -   At each node get the lengths for the descending left and right
        branches (*b*<sub>*l*</sub> and *b*<sub>*r*</sub>).
    -   At each node get the descending conditional probabilities (or
        the tip probabilities). We denote them by *L*<sub>*l*</sub> and
        *L*<sub>*r*</sub> as the left and right conditional
        probabilities respectively. Both are column vectors in this
        notation.
    -   The conditional likelihood at a node is:
        *L*<sub>*c*</sub> = *e*<sup>*Q* × *b*<sub>*l*</sub></sup>*L*<sub>*l*</sub> \* *e*<sup>*Q* × *b*<sub>*r*</sub></sup>*L*<sub>*r*</sub>.
    -   Since R does not have inbuilt functionality for column vectors,
        we treat *L*<sub>*l*</sub> and *L*<sub>*r*</sub> as row vectors
        through the following conversion that uses matrix transpose
        (denoted as <sup>**T**</sup>):
        *e*<sup>*Q* × *b*<sub>*l*</sub></sup>*L*<sub>*l*</sub> = *L*<sub>*l*</sub>(*e*<sup>*Q* × *b*<sub>*l*</sub></sup>)<sup>**T**</sup>.
    -   So, the conditional likelihood at a node is:
        *L*<sub>*c*</sub> = *L*<sub>*l*</sub>(*e*<sup>*Q* × *b*<sub>*l*</sub></sup>)<sup>**T**</sup> \* *L*<sub>*r*</sub>(*e*<sup>*Q* × *b*<sub>*r*</sub></sup>)<sup>**T**</sup>.
4.  Upon reaching the root, the tree likelihood is
    *L* = *s**u**m*(*L*<sub>*c*</sub>*π*). It is a sum of the
    conditional likelihoods weighted by the initial vector at the root.

# Calculating Likelihood on the three-taxon tree

## Step 1. Initializing Q and pi

``` r
Q <- matrix(
  c(
    -0.1, 0.1,
    0.1, -0.1
    ), 2,2, byrow = T)

pi=c(0.5, 0.5)
print(Q)
```

    ##      [,1] [,2]
    ## [1,] -0.1  0.1
    ## [2,]  0.1 -0.1

``` r
print(pi)
```

    ## [1] 0.5 0.5

## Step 2. Recoding data at tips as probabilities

We represent the tip probability vectors as matrix where each row is an
observation at the tip.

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
print(data.probs)
```

    ##    [,1] [,2]
    ## t1    0    1
    ## t2    1    0
    ## t3    0    1

## Step 3. Calculating conditional likelihoods

``` r
# Let's plot a tree to see its structure that is encoded on the objects tr$edge and tr$edge.length
plot(tr)
nodelabels()
edgelabels()
tiplabels()
```

![](Ln_estimation_files/figure-markdown_github/unnamed-chunk-8-1.png)

``` r
# tree topology
print(tr$edge)
```

    ##      [,1] [,2]
    ## [1,]    4    1
    ## [2,]    4    5
    ## [3,]    5    2
    ## [4,]    5    3

``` r
# branch lengths
print(tr$edge.length)
```

    ## [1] 1.0000000 0.5740947 0.4259053 0.4259053

### Conditional likelihood: Node 5

First we calculate Lc for the node 5 with tips t3 and t2.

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

### Conditional likelihood: the root

Now we calculate the root likelihood (node4).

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

## Step 4. Calculating the tree likelihood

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

# Combine everything altogether

We will make a function that take a rate as a paramener and returns
log-likelihood

``` r
my_Ln <- function(tr, q){
  
  Q <- matrix(
    c(
      -q, q,
      q, -q
    ), 2,2, byrow = T)
  
  pi=c(0.5, 0.5)
  #print(Q)
  #print(pi)
  
  data.probs <- matrix(c(
    0,1,
    1,0,
    0,1
  ), 3,2,byrow=T
  )
  rownames(data.probs) <- c('t1', 't2', 't3')
  
  # Lcond at Node 5
  brs=which(tr$edge[,1]==5)
  br.len=tr$edge.length[brs]
  L5=data.probs[3,] %*% t(expm(Q*br.len[1]))*(data.probs[2,]%*%t(expm(Q*br.len[2])))
  
  # Lcond at the root
  brs=which(tr$edge[,1]==4)
  br.len=tr$edge.length[brs]
  Lr=(data.probs[1,]%*%t(expm(Q*br.len[1])))*(L5 %*% t(expm(Q*br.len[2])))
  
  # tree Ln
  L=sum(Lr*pi)
  return(log(L))
}
```

Now let’s test different values of the rate parameter.

``` r
my_Ln(tr=tr, q=0.1)
```

    ## [1] -3.933242

``` r
rates=seq(0, 10, 0.1)
like=c()
for (i in rates){
  like=c(like, my_Ln(tr=tr, q=i))
}

max(like)
```

    ## [1] -2.079442

``` r
plot(rates, like, type='l')
```

![](Ln_estimation_files/figure-markdown_github/unnamed-chunk-13-1.png)

# Exercise: Calculate the likelihood for a tree with 5 taxa

Now create the Felsentein’s pruning algorithm for this tree with 5 taxa
given below.

``` r
tr <- read.tree("5_taxon.tree")
# now plot
plot(tr)
nodelabels() # blue
edgelabels() # green
tiplabels()  # yellow

data <- c(1,1,2,2, 1)
names(data) <- c('t1', 't2', 't3', "t4", "t5")
data
```

![](Ln_estimation_files/figure-markdown_github/unnamed-chunk-14-1.png)
