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

![Tree](https://github.com/sergeitarasov/Course_IPS-164/blob/main/Day_1-Likelihood_on_tree/tree-3taxa.png)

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

## Calculating Likelihood on the three-taxon tree

### Step 1. Initializing Q and pi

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

### Step 2. Recoding data at tips as probabilities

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

### Step 3. Calculating conditional likelihoods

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

#### Conditional likelihood: Node 5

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

#### Conditional likelihood: the root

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

### Step 4. Calculating the tree likelihood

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

## Combine everything altogether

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

# Exercise 1: Calculate the likelihood for a tree with 5 taxa

Code the Felsentein’s pruning algorithm for the tree with 5 taxa given
below.

``` r
tr <- read.tree("5_taxon.tree")
# now plot
plot(tr)
nodelabels() # blue
edgelabels() # green
tiplabels()  # yellow
```

![](Ln_estimation_files/figure-markdown_github/unnamed-chunk-14-1.png)

``` r
# data
data <- c(1,1,2,2, 1)
names(data) <- c('t1', 't2', 't3', "t4", "t5")
print(data)
```

    ## t1 t2 t3 t4 t5 
    ##  1  1  2  2  1

## Answer to the Exercise 1

``` r
# tree
tr <- read.tree("5_taxon.tree")
# data
data <- c(1,1,2,2, 1)
names(data) <- c('t1', 't2', 't3', "t4", "t5")

# rate matrix and pi
Q <- matrix(
  c(
    -0.1, 0.1,
     0.1, -0.1
  ), 2,2, byrow = T)

pi=c(0.5, 0.5)

# Recode data
data.probs <- matrix(c(
  1,0,
  1,0,
  0,1,
  0,1,
  1,0
), 5,2, byrow=T)

rownames(data.probs) <-  c('t1', 't2', 't3', "t4", "t5")
data.probs
```

    ##    [,1] [,2]
    ## t1    1    0
    ## t2    1    0
    ## t3    0    1
    ## t4    0    1
    ## t5    1    0

``` r
# the Felsentein's pruning algorithm

#----- Node 9
brs=which(tr$edge[,1]==9)
br.len=tr$edge.length[brs]
L9=data.probs["t2",] %*% t(expm(Q*br.len[1]))*(data.probs["t3",]%*%t(expm(Q*br.len[2])))
#-----

#----- Node 8
brs=which(tr$edge[,1]==8)
br.len=tr$edge.length[brs]
L8=data.probs["t4",] %*% t(expm(Q*br.len[1]))*(data.probs["t5",]%*%t(expm(Q*br.len[2])))
#-----

#----- Node 7
brs=which(tr$edge[,1]==7)
br.len=tr$edge.length[brs]
L7=L8 %*% t(expm(Q*br.len[1]))*(L9 %*% t(expm(Q*br.len[2])))
#-----


#----- Node 6, Root
brs=which(tr$edge[,1]==6)
br.len=tr$edge.length[brs]
L6=data.probs["t1",] %*% t(expm(Q*br.len[1]))*(L7 %*% t(expm(Q*br.len[2])))
#-----

#----- Total likelihood at the root
L=sum(L6*pi)
logL=log(L)
print(logL)
```

    ## [1] -8.644847

``` r
#-----
```

# Exercise 2: Calculate Maximum Likelihood for multiple characters using the tree with 5 taxa

Create an algorithm for the aforementioned tree with 5 taxa but custom
number of characters. This algorithm should search through the parameter
space to find the Maximum Likelihood estimate of the rate parameter.

## Answer to the Exercise 2

First, let’ create a function that takes states at tips and recodes them
as probability vectors.

``` r
to_probs <- function(tips){
  data.probs <- matrix(0, 5,2,byrow=T)
  for (i in 1:length(tips)){
    data.probs[i, tips[i]] <- 1
  }
  return(data.probs)
}

tips <- c(1,1,2,2,1)
to_probs(tips)
```

    ##      [,1] [,2]
    ## [1,]    1    0
    ## [2,]    1    0
    ## [3,]    0    1
    ## [4,]    0    1
    ## [5,]    1    0

Not let’s create a function that calculates likelihood by taking 1) a
specified value of the rate parameter; and 2) a set of characters. This
function calculates likelihood for each individual character as above.
The likelihood for the set of characters (= alignment) is the product of
the individual likelihoods if they are expressed as probabilities, or
the sum of the likelihoods if they are expressed in log units. We choose
the latter.

``` r
my_Ln2 <- function(tr, q, data){
  #--- make Q
  Q <- matrix(
    c(
      -q, q,
      q, -q
    ), 2,2, byrow = T)
  
  pi=c(0.5, 0.5)
  #-----
  
  chars.logL <- c()
  for (char.id in 1:length(data)){
    char <- as.numeric(data[[char.id]])
    data.probs <- to_probs(char)
    row.names(data.probs) <-  c("t1",  "t2",  "t3",  "t4",  "t5" )
    
    #----- Node 9
    brs=which(tr$edge[,1]==9)
    br.len=tr$edge.length[brs]
    L9=data.probs["t2",] %*% t(expm(Q*br.len[1]))*(data.probs["t3",]%*%t(expm(Q*br.len[2])))
    #-----
    
    #----- Node 8
    brs=which(tr$edge[,1]==8)
    br.len=tr$edge.length[brs]
    L8=data.probs["t4",] %*% t(expm(Q*br.len[1]))*(data.probs["t5",]%*%t(expm(Q*br.len[2])))
    #-----
    
    #----- Node 7
    brs=which(tr$edge[,1]==7)
    br.len=tr$edge.length[brs]
    L7=L8 %*% t(expm(Q*br.len[1]))*(L9 %*% t(expm(Q*br.len[2])))
    #-----
    
    
    #----- Node 6, Root
    brs=which(tr$edge[,1]==6)
    br.len=tr$edge.length[brs]
    L6=data.probs["t1",] %*% t(expm(Q*br.len[1]))*(L7 %*% t(expm(Q*br.len[2])))
    #-----
    
    #----- Total likelihood at the root
    L=sum(L6*pi)
    logL=log(L)
    #-----
    chars.logL <- c(chars.logL, logL)
  }
  # total likelihood over all characters
  return(sum(chars.logL))
}
```

Now let’s simulate evolution of 300 characters on our tree.

``` r
tr <- read.tree("5_taxon.tree")

Q <- matrix(
  c(
    -1.8, 1.8,
    1.8, -1.8
  ), 2,2, byrow = T)

hist <- sim.history(tr, Q, nsim=300)
```

    ## Done simulation(s).

``` r
# uncomment if you want to plot characters
#plot(hist)
```

Let’s extract the simulated data

``` r
order <- order(names(hist[[2]]$states))
data <- lapply(hist, function(x) x$states[order])
# our data are stored as a list
head(data)
```

    ## [[1]]
    ##  t1  t2  t3  t4  t5 
    ## "2" "2" "2" "1" "2" 
    ## 
    ## [[2]]
    ##  t1  t2  t3  t4  t5 
    ## "1" "2" "1" "1" "1" 
    ## 
    ## [[3]]
    ##  t1  t2  t3  t4  t5 
    ## "2" "2" "2" "1" "1" 
    ## 
    ## [[4]]
    ##  t1  t2  t3  t4  t5 
    ## "2" "1" "1" "1" "1" 
    ## 
    ## [[5]]
    ##  t1  t2  t3  t4  t5 
    ## "2" "1" "1" "2" "1" 
    ## 
    ## [[6]]
    ##  t1  t2  t3  t4  t5 
    ## "1" "2" "1" "2" "2"

``` r
my.chars <- matrix(unlist(data), 5, 300)
row.names(my.chars) <-  c("t1",  "t2",  "t3",  "t4",  "t5" )
# print first 10 characters for 5 taxa
print(my.chars[,1:10])
```

    ##    [,1] [,2] [,3] [,4] [,5] [,6] [,7] [,8] [,9] [,10]
    ## t1 "2"  "1"  "2"  "2"  "2"  "1"  "1"  "1"  "1"  "1"  
    ## t2 "2"  "2"  "2"  "1"  "1"  "2"  "2"  "1"  "2"  "2"  
    ## t3 "2"  "1"  "2"  "1"  "1"  "1"  "2"  "1"  "1"  "1"  
    ## t4 "1"  "1"  "1"  "1"  "2"  "2"  "1"  "1"  "1"  "1"  
    ## t5 "2"  "1"  "1"  "1"  "1"  "2"  "1"  "1"  "1"  "2"

Now, we calculate the likelihoods for a range of the rate values and
select the maximum Ln estimate.

``` r
# the range of the rate values
rates=seq(0, 6, 0.1)
like=c()
for (i in rates){
  like=c(like, my_Ln2(tr, q=i, data))
}

# plot
plot(rates, like, type='l')
```

![](Ln_estimation_files/figure-markdown_github/unnamed-chunk-20-1.png)

``` r
plot(rates[10:60], like[10:60], type='l')
```

![](Ln_estimation_files/figure-markdown_github/unnamed-chunk-20-2.png)

``` r
# maximum likelihood estimate
M.Ln <- rates[which(like==max(like))]
print(M.Ln)
```

    ## [1] 1.8
