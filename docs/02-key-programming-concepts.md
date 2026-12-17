# Key Programming Concepts

## Lecture summary

This chapter builds a foundation for writing clear, reliable R code you can reuse across labs and projects. In lab we will practice these skills and discuss the weekly reading, *A Beginner's Guide to Conducting Reproducible Research* [@AlstonRick2021].

###  Learning objectives

By the end of this chapter, you will be able to:

- Distinguish **objects**, **functions**, and **expressions** in R, and use assignment idioms confidently.
- Work with core **data structures** (vectors, matrices/arrays, lists, and data frames) and explain when to use each.
- Use **control flow** (`if`, `for`) and the **apply** family to write clear, vectorized code.
- Write and call **functions** with arguments and return values; document intent with informative names.
- Perform basic **Boolean logic** and use logical indexing for subsetting.
- Read R help, search effectively, and follow reproducible coding practices you’ll build on all term.

###  Why programming concepts matter

Across languages, programming is built from a small set of ideas that you will reuse constantly. Greg Wilson and Software Carpentry organized these ideas into a helpful list of seven [@SoftwareCarpentry2012]: 

1.  Individual things (the number 2, the character 'hello')
2.  Commands that operate on things (the + symbol, the `length` function)
3.  Groups of things (R vectors, matrices, lists, dataframes, and arrays)
4.  Ways to repeat yourself (for and while loops, apply functions)
5.  Ways to make choices (if and try statements)
6.  Ways to create chunks (functions, objects/classes, and packages)
7.  Ways to combine chunks (piping) 

In this course we focus on doing these in **R** for ecological and conservation data. The seven ideas are not seven separate skills: they fit together. For example, we store population sizes in a vector (a group), update them with a formula (a command), repeat the update in a loop, and use an `if` statement to respond to a disturbance.

###  Objects and basic types

In R, values are represented as **objects**. When you assign an object at the console, it generally appears in the Global Environment; inside a function, objects can instead exist only in that function's local environment. An object's **type** describes how its values are stored (`typeof()`), while its **class** (`class()`) helps determine how some functions behave. For simple vectors these often look similar, but they are not always the same.

Common atomic types include **double** (what R usually reports as `numeric`), **integer**, **character**, and **logical** (`TRUE`/`FALSE`). For example, `2` is stored as a double by default, while `2L` is an integer. Numeric doubles have finite precision (typically about 15–16 significant decimal digits); text is stored as character strings such as `"hello world"`. The values `NA` (missing) and `NULL` (absent or empty) are also useful to recognize.


``` r
bee_count <- 12L
site <- "meadow A"
observed <- TRUE
class(bee_count)
```

```
## [1] "integer"
```

``` r
typeof(bee_count)
```

```
## [1] "integer"
```

``` r
class(site)
```

```
## [1] "character"
```

``` r
class(observed)
```

```
## [1] "logical"
```


###  Assignments vs. expressions

An **expression** is code that R evaluates, often producing a value: `24 * 7` produces `168`. An **assignment** stores a value under a name: `hours_per_wk <- 24 * 7`. Read `<-` as “assign the result on the right to the name on the left,” not as an equation that R is solving. R evaluates many kinds of code—including assignments and control-flow constructs—as expressions, so the distinction between expressions and statements is not as strict as in some other languages.


``` r
hours_per_wk <- 24 * 7
hours_per_wk
```

```
## [1] 168
```

``` r
hours_per_wk / 7  # Using the object does not change its stored value
```

```
## [1] 24
```


###  Functions and operators

A **function** is a reusable action you call by name, like `max(15, 27)`. The values supplied inside the parentheses are **arguments**. A function evaluates its instructions and **returns** a value; for example, `mean(c(10, 20, 30))` returns `20`. Many mathematical symbols are functions in disguise (operators): `x + y` uses the `+` function. You can also write your own functions to package a calculation that you need to repeat for several species, sites, or scenarios.

A useful habit is to ask three questions whenever you encounter an unfamiliar function: *What input does it expect? What output will it return? What assumptions does it make?* Use `?mean` or `help(mean)` to inspect the documentation.


###  Core data structures

You will manipulate collections of values constantly:

- **Vector**: a one-dimensional collection of values of one atomic type. Arithmetic is often *vectorized*: an operation such as `c(2, 3, 4) * 2` works element-by-element. If you combine characters and numbers in an atomic vector, R converts them to a common type.
- **Matrix**: a two-dimensional array (rows × columns) of one atomic type. For example, a plant–pollinator interaction matrix can hold counts of visits.
- **Array**: an extension of a matrix to three or more dimensions, for example, species × sites × years.
- **Data frame**: a table with equally long columns that may have different types. Typically, each row is an observation and each column is a variable. A bee survey might have character species names, numeric body sizes, and logical native/non-native indicators.
- **List**: a collection whose components may have different types **and** sizes. A list can contain a vector, a matrix, and an entire data frame. A data frame is a special kind of list with equally long columns.

![Schematic of vectors, matrices, data frames, and lists.](fig/unit1-data-structures.png){width=95%}

In R, **indexing starts at 1**, not 0. Use `x[1]` for the first element and `x[length(x)]` for the last. The notation `x[0]` returns an empty vector, **not** the first element. This distinction matters in the population-modeling lab.

###  Comparisons and boolean logic

Comparisons produce **logical** values: `TRUE` or `FALSE`. Operators include `>`, `>=`, `==` (equal), and `!=` (not equal); combine element-by-element comparisons with `&` (and) or `|` (or). Use `!` to negate a condition. Do not confuse `=` or `<-` (assignment) with `==` (testing equality).

Suppose you count flower visits during four ten-minute watches of the same lupine patch. Which watches had at least five visits? Predict the result before running each line.


``` r
visits <- c(2, 5, 0, 8)
busy <- visits >= 5
busy
```

```
## [1] FALSE  TRUE FALSE  TRUE
```

``` r
visits[busy]
```

```
## [1] 5 8
```

``` r
sum(busy)
```

```
## [1] 2
```

The zero records a watch when you saw no visits. What would you enter if you missed that watch altogether? A comparison involving missing data (`NA`) can itself produce `NA`, so a missing value is not automatically the same as `FALSE`.


###  Control flow: `if` and `for`

Control statements direct the path of your code. Use `if (...) { ... } else { ... }` when one **TRUE/FALSE condition** determines which instructions to run, and `for (name in collection) { ... }` to repeat instructions across a collection. For example, the lab will use a loop for successive time steps and an `if` statement to determine whether a catastrophe resets the population.

A loop changes what is done on each pass; it does not automatically store the results. We often **pre-allocate** a vector such as `n <- numeric(100)` and then fill its entries so every time step is retained. Indentation is not required by R, but consistently indenting code inside braces makes the logic much easier to read. 


###  The *apply* family (repeating a calculation)

Many tasks that could be written with `for` loops can also be expressed using the *apply* family: `apply()` works across rows or columns of matrices/arrays, `lapply()` returns a list, `sapply()` attempts to simplify that result, and `mapply()` works across multiple inputs. They accept a `FUN` argument specifying which function to apply. Parallel variants such as `parallel::mclapply()` exist, but we will not need them in this unit.

For example, `apply(matrix(1:6, nrow = 2), 2, sum)` calculates a sum for each column (`2` means columns; `1` means rows). The *apply* functions are convenient ways to **repeat** a calculation, but they are not automatically faster than a well-written loop and are not the same concept as vectorized arithmetic. 


###  Writing your own functions

Encapsulate a task by defining a function:

```r
spread <- function(values) {
  out <- max(values) - min(values)
  return(out)
}
```

Well-named functions make analysis pipelines clearer, easier to test, and reusable. Here `values` is the argument, `out` is an intermediate object that exists inside the function, and `return(out)` specifies the result. A function can also accept **default values** (e.g., `p = 0.1`), which callers can override when exploring different assumptions. Test a new function with a simple input for which you can predict the result. 


###  Combining steps with pipes

Pipes let you express “do X, then Y, then Z” by chaining operations. We will use `%>%` from **magrittr/tidyverse**; base R also offers `|>`. Both pass a result forward so a multi-step analysis can be read in order. You’ll see more next week when we start building data-wrangling workflows [@Wickham2023R4DS]. 


###  R vs. Python: a quick orientation

R emerged from statistics; Python from computer science. Both are open-source and widely used in data work. We’ll use R throughout this course, but the concepts above transfer between languages. 

One difference for Python users: R commonly calls functions using `function(data)`, including **generic functions** such as `plot(data)` that can dispatch different methods based on the object's class. Python often uses `data.plot()` for methods. The ecological calculations are conceptually the same; the syntax and object systems differ.


## Demo: Programming Key Concepts part 1 (week 1)

### Starting with RStudio

To open RStudio, click on the RStudio icon in the Applications (if you
are on a Mac) or in your Programs if you are on Windows.

There are four windows in RStudio that we will refer to throughout the
workshop

1. *The R Script*: Typically the upper-left pane of RStudio.
   This is where you write R code that you can save and reuse later.
2. *The R Console*: Typically in the lower left hand corner. This is
   where you execute R code.
3. *The R Environment*: Typically in the upper right hand corner. This
   is where you can see the objects created in your R session.
4. *R "Output"*: Typically in the lower right hand corner. This
   is where you see plots, help and other R information.

For all the work in this class we will be typing code in an R
script (or an R Markdown code chunk) and then executing it in the R console.  For simple commands
(e.g. `2 + 2`) this may seem over the top, but writing in a script will help all of your work be reproducible! Think of the script as your lab
notebook.

**TIP**: Some helpful RStudio shortcuts (see the [official RStudio pane guide](https://docs.posit.co/ide/user/ide/guide/ui/ui-panes.html))
1. Run the current line of selection
   - Windows: `Ctrl-Enter`
   - Mac: `Command-Enter`
2. Source the entire script
  - Windows: `Ctrl-Shift-Enter`
  - Mac: `Command-Shift-Enter`

###  Individual things

The most basic components of a program are values ("things") and the objects we create to store them.

The most common basic "things" in R are numerics, characters,
logicals, and some special objects of various types (e.g. lists,
dataframes, etc.). We'll meet many of these as we go through the
lesson.


``` r
# A numeric
2
```

```
## [1] 2
```

``` r
# A character
"hello"
```

```
## [1] "hello"
```

###  Assignment statements 
Values can be assigned to names using `<-` (pronounced "gets" or "assignment arrow"). `=` can also assign values in many contexts, but `<-` clearly separates assignment from named function arguments. R indexes vectors starting at **1**, not 0. 


``` r
a <- 2
b <- "hello"
c <- TRUE  # This is case sensitive

# Print the different variables
a
```

```
## [1] 2
```

``` r
b
```

```
## [1] "hello"
```

``` r
c
```

```
## [1] TRUE
```

We can figure out the type of these things using the `class` function

``` r
class(a)
```

```
## [1] "numeric"
```

``` r
class(b)
```

```
## [1] "character"
```

``` r
class(c)
```

```
## [1] "logical"
```
    
###  Commands that operate on things

Just storing data in variables isn't much use to us. Right away, we'd like to start performing operations and manipulations on data and variables.

There are three very common means of performing an operation on a
thing.

**Use an operator** 

All of the basic math operators work like you think they should for
numbers. They can also do some useful operations on other things, like characters.


``` r
# Standard math operators work as expected on numbers
a <- 2
b <- 3
a + b  # Addition
```

```
## [1] 5
```

``` r
a * b  # Multiplication
```

```
## [1] 6
```

``` r
a ^ b  # Powers
```

```
## [1] 8
```

``` r
a / b  # Division
```

```
## [1] 0.6666667
```

``` r
1:10
```

```
##  [1]  1  2  3  4  5  6  7  8  9 10
```

**Use a function**

A function is a block of code with a specific input(s) and output. There are thousands of functions that operate on things.

``` r
class(3.3)
```

```
## [1] "numeric"
```

``` r
round(3.3)
```

```
## [1] 3
```

``` r
as.integer(3.3)
```

```
## [1] 3
```

``` r
paste("3.3 rounded is", round(3.3))  # Paste together characters and integers
```

```
## [1] "3.3 rounded is 3"
```

To find out what a function does, type `?` before the function name; look for **Usage**, **Arguments**, and **Value** in the help page.


``` r
?round
round(4.567, digits=1)
```

```
## [1] 4.6
```

> **Tip**: R help pages can be hard to read at first. Searching for examples can help, but check that an online answer uses current syntax. Useful resources include:

> 
>   1. [Stack Overflow](https://stackoverflow.com/questions/tagged/r)
>   2. [R for Data Science (2nd edition)](https://r4ds.hadley.nz/) [@Wickham2023R4DS]

Many useful functions are in external packages and you need to install
them and load them into the R environment.  For example, what if we
wanted to figure out how to do a negative binomial regression in R?


``` r
# ?glmer.nb
```

That may not work yet because the function lives in an external package called `lme4`. We need to install the package **once**, then load it in each new R session with `library(lme4)`. We do not install packages during book compilation.


``` r
# Run interactively ONCE (not as part of knitting the book):
install.packages("lme4", repos = "https://cloud.r-project.org")
library(lme4)
?glmer.nb
```

There are thousands of R packages with many useful functions and
datasets!  That is one of the huge advantages of R, everyone can
contribute.

###  Groups of things
**Vectors (1D)** 
We can create groups of things with functions. A simple group is a vector, similar to a column of data.


``` r
week.days <- c("Monday", "Tuesday", "Wednesday", "Thursday", "Friday")
week.days
```

```
## [1] "Monday"    "Tuesday"   "Wednesday" "Thursday"  "Friday"
```

``` r
test.scores <- c(99.9, 100, 98.7, 20)
test.scores
```

```
## [1]  99.9 100.0  98.7  20.0
```

**Matrices (2D)**

All elements must be the same class. Matrices are great for storing the results of simulations (like what we will be doing today).


``` r
parasite.screenings <- matrix(sample(0:1, 100, replace=TRUE), nrow=10, ncol=10)
parasite.screenings
```

```
##       [,1] [,2] [,3] [,4] [,5] [,6] [,7] [,8] [,9] [,10]
##  [1,]    0    1    1    1    0    1    0    1    0     0
##  [2,]    0    0    0    1    1    0    1    1    1     0
##  [3,]    1    0    0    0    1    0    1    1    1     0
##  [4,]    0    1    1    0    0    1    1    1    1     1
##  [5,]    0    1    1    1    1    0    0    1    1     0
##  [6,]    1    1    1    0    0    0    1    0    0     1
##  [7,]    1    1    0    0    0    1    1    1    0     1
##  [8,]    1    1    0    1    0    1    1    1    0     0
##  [9,]    0    0    0    1    1    0    0    1    0     0
## [10,]    1    1    0    0    1    0    0    1    1     0
```

**Data frames (2D)**

Data frames can have columns of different types. We will not be using data frames much today, but they are a good fit for field observations that combine site names, abundance counts, dates, and other variables.


``` r
# data frames
bee.surveys <- data.frame(species = c("Bombus occidentalis", "Apis mellifera"), 
                          ORnative = c("yes", "no"), 
                          bodysize = c(3.1, 2.1)
)

bee.surveys$ORnative
```

```
## [1] "yes" "no"
```

``` r
class(bee.surveys$ORnative)
```

```
## [1] "character"
```

``` r
bee.surveys[, 3]
```

```
## [1] 3.1 2.1
```

``` r
class(bee.surveys$bodysize)
```

```
## [1] "numeric"
```

**Lists (components of different types and sizes)**

Lists can contain components of different sizes, dimensions, and types. Data frames are special lists where the columns have the same number of rows. We will not be using these today but they may be relevant for your final projects because they are so flexible. 


``` r
# lists 
all.bee.data <- list(parasites = parasite.screenings, 
                  bee.surveys)


all.bee.data$parasites
```

```
##       [,1] [,2] [,3] [,4] [,5] [,6] [,7] [,8] [,9] [,10]
##  [1,]    0    1    1    1    0    1    0    1    0     0
##  [2,]    0    0    0    1    1    0    1    1    1     0
##  [3,]    1    0    0    0    1    0    1    1    1     0
##  [4,]    0    1    1    0    0    1    1    1    1     1
##  [5,]    0    1    1    1    1    0    0    1    1     0
##  [6,]    1    1    1    0    0    0    1    0    0     1
##  [7,]    1    1    0    0    0    1    1    1    0     1
##  [8,]    1    1    0    1    0    1    1    1    0     0
##  [9,]    0    0    0    1    1    0    0    1    0     0
## [10,]    1    1    0    0    1    0    0    1    1     0
```

You can create a vector of a specified length with `vector()`. By default its mode is `logical`; `vector("numeric", 10)` instead creates ten zeros. Pre-allocating a vector before a long loop avoids having to repeatedly grow it. 


``` r
# Empty vector with a type and length
vector("character", length = 10)
```

```
##  [1] "" "" "" "" "" "" "" "" "" ""
```

You can join values into a vector using `c()`. Remember that a newly created numeric vector already contains zeros, so `vector("numeric", 1)` is not an empty (length-zero) vector.


``` r
# Make an empty vector
x <- vector("numeric", 1)

# Add 2 to x
x <- c(x, 2)
x
```

```
## [1] 0 2
```

``` r
# Make a numeric vector with numbers 1 - 10
y <- 1:10  
y
```

```
##  [1]  1  2  3  4  5  6  7  8  9 10
```

``` r
# Add y to x
z <- c(x, y)
z
```

```
##  [1]  0  2  1  2  3  4  5  6  7  8  9 10
```
    
You can then select specific entries of a vector by their *index*. In R, `z[1]` is the first value and `z[length(z)]` is the last; `z[0]` is empty.


``` r
# Look at the first thing. Index 1
z[1]
```

```
## [1] 0
```

``` r
# Look at the 2-5 things. Indices 2 - 5
z[2:5]
```

```
## [1] 2 1 2 3
```

``` r
# Look at the last thing without hard-coding an index
z[length(z)]
```

```
## [1] 10
```

You can also make vectors of number sequences


``` r
# Sequence of 1 through 10
a <- 1:10
a
```

```
##  [1]  1  2  3  4  5  6  7  8  9 10
```

``` r
# Sequence from 0 to 10 with 25 equally spaced elements
b <- seq(0, 10, length=25)
b
```

```
##  [1]  0.0000000  0.4166667  0.8333333  1.2500000  1.6666667  2.0833333
##  [7]  2.5000000  2.9166667  3.3333333  3.7500000  4.1666667  4.5833333
## [13]  5.0000000  5.4166667  5.8333333  6.2500000  6.6666667  7.0833333
## [19]  7.5000000  7.9166667  8.3333333  8.7500000  9.1666667  9.5833333
## [25] 10.0000000
```

###  Comparisons and Booleans
**Comparison operators** 
Comparison (also called logical) operators compare two things. This amounts to asking R a question

1. `x > y`: R, is x greater than y?
2. `x == y`: R, is x the same as y?
3. `x <= y`: R, is x less than or equal to y?
4. `x & y`: R, are both x and y `TRUE`?
5. `x | y`: R, is either x or y `TRUE`?

R will either answer `TRUE` or `FALSE`


``` r
(1 > 3)
```

```
## [1] FALSE
```

``` r
a <- (1 > 3)
(3 == 3)
```

```
## [1] TRUE
```

``` r
b <- (3 == 3)

a
```

```
## [1] FALSE
```

``` r
class(a)
```

```
## [1] "logical"
```

``` r
b
```

```
## [1] TRUE
```

``` r
### Combining logical questions
a | b
```

```
## [1] TRUE
```

``` r
a & b
```

```
## [1] FALSE
```

You can also use comparisons to subset vectors or matrices. This is called **logical indexing**. For example, let's select only the values greater than 2. Note that logical indexing of a matrix with a single condition returns a vector; row/column dimensions are not preserved.


``` r
# Vector logical indexing 
z <- c(1, 2, 3, 4)
z
```

```
## [1] 1 2 3 4
```

``` r
y <- z[z > 2]
y
```

```
## [1] 3 4
```

``` r
# Matrix logical indexing
m <- matrix(1:10, nrow=2, ncol=5)
m
```

```
##      [,1] [,2] [,3] [,4] [,5]
## [1,]    1    3    5    7    9
## [2,]    2    4    6    8   10
```

``` r
m2 <- m[m > 2]
m2
```

```
## [1]  3  4  5  6  7  8  9 10
```

**Aggregating comparisons**


``` r
parasite.screenings[1, ] ==1
```

```
##  [1] FALSE  TRUE  TRUE  TRUE FALSE  TRUE FALSE  TRUE FALSE FALSE
```

``` r
sum(parasite.screenings[1, ] ==1)
```

```
## [1] 5
```

### Control statements - for (repeating yourself)

In this section and the next, we really start to take advantage of the power of programming languages to do things for us automatically.

We start here with ways to repeat yourself. For loops in R are useful when you want to cycle over all of the items in a collection (such as all of the elements of a vector). 


``` r
word <- c("o", "x", "y", "g", "e", "n")

for(char in word){
    print(paste(char, "*"))
}
```

```
## [1] "o *"
## [1] "x *"
## [1] "y *"
## [1] "g *"
## [1] "e *"
## [1] "n *"
```

What is the value of char?


``` r
char
```

```
## [1] "n"
```

You can sum a collection of numbers with a loop (although `sum()` is simpler for this particular task).


``` r
# Sum all of the values in a collection using a for loop
numlist <- c(1, 4, 77, 3)

total <- 0
for(num in numlist){
  total <- total + num
}

total
```

```
## [1] 85
```
    
We often want to loop over indexes of collections


``` r
wordlist <- c('hi', 'hello', 'bye')
wordrange <- 1:length(wordlist)
wordrange
```

```
## [1] 1 2 3
```

``` r
for(i in wordrange){
  print(wordlist[i])
}
```

```
## [1] "hi"
## [1] "hello"
## [1] "bye"
```
    
Once we start looping through large numbers of values it is often easier to interpret results with a plot. We will cover plotting in more detail next week, but here is a quick example.


``` r
x <- 1:100
y <- x^2

### column bind the two vectors together
z <- cbind(x, y)

### More on plotting in two weeks :) 
ggplot2::ggplot(as.data.frame(z), ggplot2::aes(x=x, y=y)) + ggplot2::geom_line()
```

<img src="02-key-programming-concepts_files/figure-html/unnamed-chunk-31-1.png" alt="" width="672" />

### Control statements - if (making choices)
Often we want to check if a condition is `TRUE` and take one action if it is, and another action if the condition is `FALSE`. We can achieve this in R with an if statement.

You can use any expression that returns a boolean value (`TRUE` or `FALSE`) in an if statement. 

**if and else** 

``` r
num <- 42
if(num > 100){
    print('greater')
}else{
    print('not greater')
}
```

```
## [1] "not greater"
```

``` r
print('done')
```

```
## [1] "done"
```

Conditional statements don’t have to include an else. If there isn’t one, R simply does nothing if the test is FALSE. 


``` r
num <- 107
print('before conditional...')
```

```
## [1] "before conditional..."
```

``` r
if(num > 100){
    print(paste(num,' is greater than 100'))
}
```

```
## [1] "107  is greater than 100"
```

``` r
print('...after conditional')
```

```
## [1] "...after conditional"
```

We can also chain several tests together using `else if (...) { ... }`.
The following R code uses else if to print the sign of a number.


``` r
num <- 42

if(num > 0){
    print(paste(num, 'is positive'))
} else if(num == 0){
    print(paste(num, 'is zero'))
}else{
    print(paste(num, 'is negative'))
}
```

```
## [1] "42 is positive"
```

``` r
print('all done')
```

```
## [1] "all done"
```

We can also combine logical conditions using `&` (and) or `|` (or). `&` is `TRUE` only if both conditions are `TRUE`:


``` r
num1 <- 1
num2 <- -1
if(num1 > 0 & num2 >= 0){
    print('both Questions are true')
}else{
    print('at least one Question is false')
}
```

```
## [1] "at least one Question is false"
```

`|` is `TRUE` if either condition is `TRUE`:


``` r
num1 <- 1
if(num1 < 0 | num1 >= 0){
    print('at least one test is true')
}
```

```
## [1] "at least one test is true"
```

###  Creating chunks
**Writing functions**
One way to write a program is to simply string together commands, like the ones described above, in a long file, and then to run that file to generate your results. This may work, but it can be cognitively difficult to follow the logic of programs written in this style. Also, it does not allow you to reuse your code easily - for example, what if we wanted to run our logistic growth model for several different choices of initial parameters?

One important way to "chunk" code into more manageable pieces is to create functions and then gather related functions into scripts or packages. R packages contain functions and may also contain datasets and other objects. Below we will discuss how to create functions in R. Functions are good for making code more **reusable**, **readable**, and **maintainable**.

We can create a function to do whatever we like. We need to give it a name, define its inputs (arguments), and decide what value it should return. 


``` r
spread <- function(x){
  out <- max(x) - min(x)
  return(out)
}

spread(1:100)
```

```
## [1] 99
```

Another example: 

``` r
convert_fahr_to_celsius <- function(fahr_temp) {
  cel_temp <- (fahr_temp - 32) * (5 / 9)
  return(cel_temp)
}
```

A function has a few crucial parts:

1. A name (`convert_fahr_to_celsius`)
2. Arguments (`fahr_temp`)
3. A return value (`cel_temp`).  One feature unique to R is that the return statement is not required. R automatically returns whichever variable is on the last line of the body of the function. An explicit `return()` can make the intended output especially clear to beginners, although it is not required.

Next, we get to use the function. You pass in *arguments* to the function. 
    

``` r
# Freezing point of water
convert_fahr_to_celsius(32)
```

```
## [1] 0
```

``` r
# Boiling point of water
convert_fahr_to_celsius(212)
```

```
## [1] 100
```

You **always** want to document your function to describe what it does.  You can do that with comments. Use full sentences and describe the inputs and outputs.


``` r
convert_fahr_to_celsius <- function(fahr_temp) {
  # Function argument temp (numeric) in Fahrenheit  and converts 
  # it to Celsius (numeric).
  cel_temp <- (fahr_temp - 32) * (5 / 9)
  return(cel_temp)
}
```

Functions can also have default parameters, which don't need to be passed as arguments when the function is called. Beginning with a function with no defaults:


``` r
    say_hello <- function(time, people){
        # Function takes two character inputs and returns a pleasant greeting.
        return(paste('Good', time, people))
    }
    say_hello('afternoon', 'friends')
```

```
## [1] "Good afternoon friends"
```

What happens when you try this


``` r
# say_hello('afternoon')
```

You must pass in two arguments because that is how you defined the function! If we were writing a function many people might use, we would want to check the inputs were correct (known as "defensive programming") instead of letting R throw an error. 
Let's now give `people` a default value.  In the example below, people will now have the value of `world` unless we explicitly specify otherwise.


``` r
say_hello <- function(time, people='world'){
  # Function returns a pleasant greeting
  return(paste('Good', time, people))
}

# Default is returned
say_hello('afternoon')
```

```
## [1] "Good afternoon world"
```

``` r
say_hello('afternoon', 'students')
```

```
## [1] "Good afternoon students"
```



## Demo: Exponential Population Growth (week 2)

> **Learning goals**  
> • Simulate **deterministic exponential growth**.  
> • Explore how **initial size** \(N_0\) and **growth rate** \(r\) shape trajectories.  
> • Compute **doubling time** \(T_d = \ln 2 / r\) and **time to reach a threshold**.  

### Exponential population growth model

Exponential growth assumes the population changes proportionally to its current size:
\[
N_t \;=\; N_0 \, e^{r t},
\]
where \(N_0\) is the initial size and \(r\) is the **per-time growth rate** (with units such as day\(^{-1}\)). With \(r>0\), the population grows; with \(r<0\), it declines. This model assumes the per-capita growth rate stays constant, with no density dependence.

- **Doubling time:** \(T_d = \dfrac{\ln 2}{r}\) for \(r>0\) (time until \(N_t\) doubles; a declining population instead has a *halving time*).  
- **Time to threshold \(N^\*\):** \(t^\* = \dfrac{\ln(N^\*/N_0)}{r}\), when the threshold is reachable in the direction of growth. These are **continuous-time** expressions; the displayed curves sample them at discrete times.

---

### Simulate & plot a single scenario


``` r
set.seed(1)  # reproducibility for optional noise below
```

First we will write a function to compute the population size and time step t. 


``` r
calcN <- function(N0, r, t){
### N0 is the initial population size, r is the growth rate, and t is the time step
 N <- N0 * exp(r * t)
 return(N)
}
```

Set parameters (tweak live to show effects of **N0** and **r**):


``` r
N0 <- 50        # initial size
r  <- 0.08      # growth rate per time step
T  <- 50        # number of time steps
t <- 0:T

N <- calcN(N0=N0, r=r, t=t)

head(data.frame(t, N), 5)
```

```
##   t        N
## 1 0 50.00000
## 2 1 54.16435
## 3 2 58.67554
## 4 3 63.56246
## 5 4 68.85639
```

Plot the trajectory:


``` r
plot(t, N, type = "l", main = "Deterministic exponential growth",
       xlab = "Time (t)", ylab = "N_t")
```

<img src="02-key-programming-concepts_files/figure-html/plot-deterministic-1.png" alt="" width="576" />

Compute **doubling time** directly from `r`:


``` r
Td <- log(2) / r
Td
```

```
## [1] 8.66434
```

``` r
calcDoublingTime <- function(r){
  double.t <- log(2)/r 
  return(double.t )
}

calcDoublingTime(1.0)
```

```
## [1] 0.6931472
```

Compute **time to threshold** \(N^\* = 10{,}000\) (can change this number to explore different dynamics):


``` r
N_star <- 10000
t_star <- (log(N_star) - log(N0)) / r
t_star
```

```
## [1] 66.22897
```

``` r
calcTstar <- function(Nstar, N0, r){
  tstar <- (log(Nstar) - log(N0))/r
  return(tstar)
}

calcTstar(Nstar = 10^10, N0 = 1, r = 0.01)
```

```
## [1] 2302.585
```

---

### Compare two growth rates 

Side‑by‑side curves make the influence of \(r\) obvious.


``` r
r1 <- 0.05
r2 <- 0.10
t  <- 0:T
N1 <- calcN(N0, r1, t)
N2 <- calcN(N0, r2, t)

matplot(t, cbind(N1, N2), type = "b", pch = 1:2, col = 1:2,
          xlab = "Time (t)", ylab = "N_t",
          main = "Exponential growth with two r values")

legend("topleft", legend = c(paste("r =", r1), paste("r =", r2)),
         pch = 1:2, col = 1:2, bty = "n")
```

<img src="02-key-programming-concepts_files/figure-html/compare-two-1.png" alt="" width="576" />

**Observation.** Small changes in \(r\) cause large differences later in time.

---

### In class challenge

1) Change `r` from a negative to a positive number, trying 10 different numbers (for example, -0.1 to 1). HINT: use a for loop.  Describe what the different `r` do to the population dynamics. 


``` r
calcN <- function(N0, r, t){
  # N0: initial population size, r: growth rate, t: time step
  N <- N0 * exp(r * t)
  return(N)
}

N0     <- 10          # initial population
Tmax   <- 20          # number of time steps
rvals  <- seq(-0.1, 1, length.out = 10) 

outN <- matrix(NA, nrow = Tmax, ncol = length(rvals))

for(i in 1:length(rvals)){
  this.r <- rvals[i]
  outN[, i] <- calcN(N0, this.r, 1:Tmax)
}

colnames(outN) <- round(rvals, 2)

matplot(1:Tmax, outN, type = "l", lty = 1, lwd = 2,
        col = viridis::viridis(length(rvals)),
        xlab = "Time step", ylab = "Population size (N)",
        main = "Population trajectories across r values")
legend("topleft", legend = round(rvals, 2),
       col = viridis::viridis(length(rvals)), lty = 1, cex = 0.8)
```

<img src="02-key-programming-concepts_files/figure-html/unnamed-chunk-81-1.png" alt="" width="672" />


2) Another quantity that can grow approximately exponentially **early in an outbreak** is the number of infectious cases. A more realistic model of an outbreak tracks susceptible, infected, and recovered individuals (an **SIR model**). The exponential approximation is useful before susceptible individuals become depleted, but it cannot predict when an entire city would be infected.

For this hypothetical exercise, suppose one infectious individual is introduced into a wholly susceptible population of 178,786. **At what time would a simple, unconstrained exponential curve reach 178,786?** Treat that time as a mathematical benchmark, **not** a prediction that everyone will be sick at once. We are deliberately not incorporating immunity, recovery, heterogeneous contact, or intervention. 

- \(R_0\) = basic reproduction number (expected secondary infections from one infectious person in a fully susceptible population),

- \(r\) = early exponential growth rate (per time unit, e.g., per day),

- \(T_g\) = generation interval (time between infection in one person and their secondary cases).

For a **simplifying assumption of a fixed generation interval**, \(r \approx \ln(R_0) / T_g\). This is an approximation, not a general identity for every generation-interval distribution. We use **12 days as an illustrative interval** for the calculation below; changing that assumption changes the result.

![Conceptual distinction between the reproduction number and the growth rate.](fig/unit1-reproduction-and-growth.png){width=95%}


``` r
calcTstar <- function(Nstar, N0, r){
  tstar <- (log(Nstar) - log(N0))/r
  return(tstar)
}

calcN <- function(N0, r, t){
### N0 is the initial population size, r is the growth rate, and t is the time step
 N <- N0 * exp(r * t)
 return(N)
}

R0 <- 9
Tg <- 12  # mean generation interval (days)

r <- log(R0) / Tg
r
```

```
## [1] 0.183102
```

``` r
N0 <- 1
t <- 0:100   # days
N <- calcN(N0, r, t)

calcTstar(Nstar = 178786, N0 = 1, r = r)
```

```
## [1] 66.0503
```

``` r
## can also plot without the log = y, but it is easier to see the cutoff this way
plot(t, N, type = "l", log = "y", ylab = "Infected", xlab = "Days",
     main = "Hypothetical early exponential projection (not an SIR model)")
abline(h = 178786, col = "red", lty = 2)
```

<img src="02-key-programming-concepts_files/figure-html/unnamed-chunk-82-1.png" alt="" width="672" />

``` r
## The unconstrained exponential curve crosses the benchmark near day 66.
## This does NOT mean the entire city would be infected by then.
```




##  Discussion & Reflection — Reproducible Research Alston & Rick (2021)

Read [*A Beginner’s Guide to Conducting Reproducible Research*](https://doi.org/10.1002/bes2.1801) [@AlstonRick2021].

<div style="margin: 1rem 0;">
<embed src="readings/reading-Alston2020.pdf" type="application/pdf" width="100%" height="800px" />
</div>

---

### Pre‑class reflection (please submit short answers via canvas)

1. In your own words, what does **computational reproducibility** mean? Give one concrete example from your work or coursework where results would *not* be reproducible without extra effort.
2. List **two benefits to you** (the analyst) and **two benefits to the community** of making your work reproducible.
3. Which barrier feels most real for you right now: **complexity**, **technological change**, **human error**, or **intellectual property**? Explain with a 2–3 sentence example.
4. Commit to **one specific step** you will implement in your current/future research (student thesis, etc.) (e.g., a file‑naming scheme, a README template, version control, dynamic documents). Why this step?

---

### In‑class small‑group prompts

*Before analysis:* data storage & organization:

- Sketch a **project folder layout** for the current/next lab (e.g., `data-raw/`, `data/`, `R/`, `figs/`, `doc/`).  
- Decide what belongs in **raw** vs **clean** data; outline a **metadata** plan (variables, units, data provenance).  
- Propose a **backup strategy** (locations, frequency) and a **file‑naming convention** that encodes version/date.

**Human error scenarios**
Consider: a collaborator overwrites a cleaned dataset; a figure is updated but not the manuscript numbers; code runs only on one laptop.  

- For **each**, describe how a reproducible workflow would **prevent or catch** the issue.

**Reproducibility checklist**

- Draft a **reproducibility checklist** (6–10 items) tailored to the current lab or for this class's final project. 

**Final thoughts** 

- One **question** you still have.  




## Lab: Programming Key Concepts




### Lesson Overview

The goal of this module is to strengthen your knowledge of basic programming concepts that transfer across languages, how they fit together, and how you can use them to become a better scientist. We will practice these concepts by modeling the logistic growth of a population. 

**Conservation/ecology Topics**

- Simulate population dynamics under logistic growth and explore how catastrophes alter those dynamics. 

**Computational Topics**


By the end of this R lesson, you will be able to:

-  Gain familiarity with six of the seven core programming concepts discussed in the lecture.
-  Use R to write simple functions that use these core elements.
-  Make and save simple plots using base R.

We encourage you to make liberal use of your fellow students, GE, and professor as we proceed through these modules. We will work in pairs. 

### Review: The Seven Core Concepts

As described by Greg Wilson and Software Carpentry, we can organize programming into seven core ideas [@SoftwareCarpentry2012]:

1.  Individual things (the number 2, the character 'hello')
2.  Commands that operate on things (the + symbol, the `length` function)
3.  Groups of things (R vectors, matrices, lists, dataframes, and arrays)
4.  Ways to repeat yourself (for and while loops, apply functions)
5.  Ways to make choices (if and try statements)
6.  Ways to create chunks (functions, objects/classes, and packages)
7.  Ways to combine chunks (piping) (for next week)

**TIP reminder**: Some helpful R studio shortcuts
1. Run the current line of selection
   - Windows: `Ctrl-Enter`
   - Mac: `Command-Enter`
2. Source the entire script
  - Windows: `Ctrl-Shift-Enter`
  - Mac: `Command-Shift-Enter`


### Question 1: Population dynamics

Imagine counting nesting female bees at the same meadow each spring. Nest sites and flowers are plentiful when only ten females return. As the population grows, more bees compete for those resources. How would that change the number you expect to find next spring?

A commonly used **discrete-time** equation for logistic population growth is

$$n(t + 1) = n(t) + r\,n(t)\left[1 - \frac{n(t)}{K}\right]$$

where \(n(t)\) is the population size at time \(t\), \(r\) is the growth parameter *per time step*, and \(K\) is the carrying capacity of the habitat. The term \(1-n(t)/K\) reduces growth as the population approaches the carrying capacity. If the population is well below \(K\), growth is positive; at \(n(t)=K\), the change is zero. In a discrete-time model, sufficiently large values of \(r\) can cause overshooting or oscillation rather than smooth approach to \(K\) [@May1976].

![Two example trajectories of the discrete-time logistic model with the same initial population and carrying capacity but different growth parameters.](fig/unit1-logistic-trajectories.png){width=95%}

**Indexing reminder:** R vectors start at index **1**, not zero. We will use `n[1]` for the first stored population size, even when discussing an initial population mathematically called \(n_0\). We use time steps 1–100 in the code so the indexes and times agree.

To get started, write R expressions that do the following:

- 1a. Create variables for `r`, `K`, and `n0`, setting these equal to 0.6, 100, and 10, respectively.


``` r
# your code here
```

###  Question 2: Using operators and functions

- 2a. Create the variable `n1` (n at t=1) and calculate its value using the logistic growth equation. Do the same for `n2` and `n3`.

Your first unrounded update should give a model population of 15.4.


``` r
# your code here
```

- 2b. Check the type of `n2` - what is it?


``` r
# your code here
```

- 2c. Modify your calculations for `n1`, `n2` and `n3` so that these values are rounded to the nearest integer (so no decimal places). If you have forgotten the name of the function that rounds numbers, try googling it (or look back at the lecture demo above). If you are unsure of the arguments to the function, check the help file using ?


``` r
# your code here
```
    
###  Question 3: Storing and indexing data

- 3a. Store `n0`, `n1`, `n2`, and `n3` in a single vector instead of separate variables. Pre-allocate it using `n <- vector("numeric", 4)` (this creates four zeros), then assign each value by its index. You could also use `c()`, but practice indexing and pre-allocation here.


``` r
# your code here
```

- 3b. Get the first and last values in the vector, calculate their ratio, and print out "Grew by a factor of" followed by the result.


``` r
# your code here
```

- 3c. Extract the last value of your n vector in two different ways: first, by using the index for the last item in the vector, and second, without "hard coding" the index and instead using a function to work out the index for the last element.  HINT: the `length()` function may be useful.


``` r
# your code here
```

###  Question 4: Storing data and logical indexing

- 4a. Pre-allocate a numeric vector called `n` containing 100 entries (initially zeros), one for each of 100 time steps. 


``` r
# your code here
```

- 4b. Let each time step represent one spring census. Create a vector `t` containing the **99 update indices** from 2 through 100. For example, `t[1]` should be 2, `t[2]` should be 3, etc. Why do we have 99 updates but 100 stored population sizes?


``` r
# your code here
```

- 4c. Set `n[1]` to the initial population size of 10, then use the logistic equation to fill in `n[2]` through `n[5]` by hand. The result for each time step depends on the population at the previous step. 

Each update uses the same equation as in Question 2.


``` r
# your code here
```

Rather painful! Hard to imagine we could fill in the rest without making a mistake with our indexing. In the next Question of the lab we will learn how to repeat ourselves without copy-pasting like in the above.

- 4d. Use logical indexing to identify the entry of `t` equal to 3, then use that time value as an index to extract the corresponding value of `n`. (Hint: `t` contains 99 indices but `n` contains 100 values, so do not apply a 99-element logical vector directly to `n`.)


``` r
# your code here
```

###  Question 5: Using loops to repeat calculations

Exciting next step: let's automate our calculation of `n`. Building on what you did in Question 4, do the following:

- 5a. Write a `for` loop to fill in the values of `n` for the remaining time steps. Loop over the values of `t` (2 through 100), using each value as the index of `n` that you are updating. (Why does `t` start at 2 and not at 1?)


``` r
# your code here
```

- 5b. Plot `n` against the full sequence of times 1 through 100. HINT: The loop used `t <- 2:100`, but the graph should include the initial value at time 1 as well. 


``` r
# your code here
```

- 5c. Suppose restoration adds nest sites. Double `K`, keep `r` at 0.6, and rerun your loop. Where does the population settle? Now restore `K = 100` and try 1.9 for `r`. Describe how the population approaches that level.


``` r
# your code here
```

- 5d. What happens if you set `r` to 3?


``` r
# your code here
```

###  Question 6: Making the model stochastic with an if statement

Suppose a spring flood washes out nests at the meadow. In our model, each year has a 10% chance of a flood. In a flood year we reset the population to `n0`, representing the females that establish nests afterward. Start with your loop from Question 5 and the original values of `r` and `K`.

- 6a. Create a variable called `cata`, for catastrophe, that will be `TRUE` if a catastrophe has occurred, and `FALSE` if it hasn't. A simple way to do this is to generate a random number using `runif(1)` (draw from a uniform 0,1 distribution once, see ?runif), which will give you a random number between 0 and 1. Check whether this number is less than 0.1 - this check will be `TRUE` 10% of the time.


``` r
# your code here
```

- 6b. Using your logical variable `cata`, add an `if` statement to the `for` loop that checks whether a catastrophe occurs at each time step. If it does, reset the population to the **initial population size, `n0`** (or `n[1]` if you have kept it unchanged). Otherwise, perform the usual logistic growth calculation.
HINT: `cata` must be generated **inside** the loop to get a new random draw on each iteration. Remember that `n[0]` is empty in R.


``` r
# your code here
```

- 6c. Plot your results. Run the code again to see a different growth trajectory.


``` r
# your code here
```

- 6d. Now that you have the vector `n`, count the number of time steps in which the population was above 50. Although you can do this with a `for` loop (checking each value of `n` and incrementing a counter), you can do it in one line with a logical operation. HINT: If you take the sum of a logical vector (using `sum()`), it will give you the number of `TRUE` values (since a `TRUE` is considered to be a 1, and False is a 0).


``` r
# your code here
```

###  Question 7: Creating a logistic growth function

- 7a. Finally, let's turn our logistic growth model into a function that we can reuse. Start by writing a function to calculate \(n(t+1)\). It should take \(n(t)\), `r`, and `K` as arguments and return \(n(t+1)\). 

Check your function with the first update from Question 2.
 

``` r
# your code here
```
 
- 7b. Create a function called `logistic_growth` with **five** arguments: `r`, `K`, `n0`, `p` (the probability of a catastrophe), and `nsteps` (the number of stored time steps, including the initial value). Make `p` a default argument with a default value of 0.1. Have your function recreate your loop from Question **6b** (simulate a catastrophe or grow the population otherwise). Return a two-column **matrix or data frame** containing time `t` and population size `n`. Give the columns informative names.
 
- 7c. Write a nice comment describing what your function does. In addition, use comments with full sentences to describe the intention of each section of code. 


``` r
# your code here
```

- 7d. Call your function with different values of the parameters to make sure it works.

Store the returned results and make a plot from it.


``` r
# your code here
```

- 7e. Explore different values of `p` and see how they change the trajectories. Describe what happens. Consider using `set.seed()` before a run so you can reproduce the same sequence of random events when debugging.
ANSWER: .... 

### Question 8 (Extra credit or graduate students)

**Analyze and simulate a discrete-time predator–prey system.**

1. Simulate dynamics for two parameter sets.
2. Visualize trajectories through time. 

We use logistic prey growth, a linear functional response, and linear predator mortality:
\[
\begin{aligned}
N_{t+1} &= N_t + r\,N_t\left(1-\frac{N_t}{K}\right) - a\,N_t P_t,\\
P_{t+1} &= P_t + e\,a\,N_t P_t - m\,P_t,
\end{aligned}
\]
where \(N_t\) = prey abundance, \(P_t\) = predator abundance, and parameters \(r,K,a,e,m>0\). The prey follow logistic growth but are consumed by predators; predators gain from consuming prey and lose individuals to mortality. The two equations must be updated **simultaneously using the previous time step's values**, not by using a newly updated prey value to calculate predators.

- 8a: Use \(r=0.5\), \(K=250\), \(a=0.008\), \(e=0.08\), and \(m=0.12\), with initial conditions \(N_0=100,\;P_0=20\). Simulate for \(T=200\) updates (so you have 201 values including the initial condition). Make a time-series plot of \(N_t\) and \(P_t\).

- 8b: Repeat the simulation with **higher predator mortality**, \(m=0.28\) (all other parameters unchanged). Compare the dynamics with part (a), including the visualization. 

- 8c: What does this illustrate about the conditions required for predator persistence? Are the two parameter sets ecologically different? 
