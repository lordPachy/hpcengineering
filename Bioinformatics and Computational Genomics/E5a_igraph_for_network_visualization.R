### Network visualization with igraph

### chunk 1
# Prepare the environment for the network generation and the network analysis

setwd("~/Desktop/HPCE/hpcengineering/Bioinformatics\ and\ Computational\ Genomics")

#install.packages("igraph")
library(igraph) # Load the igraph package

# Let's create the first graph: undirected graph with 5 nodes and 3 edges. 
# The numbers are interpreted as vertex IDs, and the edges are 1--2, 2--3, 3--1.

g1 <- make_graph(edges=c(1,2, 2,3, 3,1), n=5, directed=F)#, n=6) #by default directed=T
g1[]#adjacency matrix
g1

# A simple plot of the network

plot(g1)

g1 <- make_graph(edges=c('m','n', 'n',3, 2,3, 5,1), directed=T)#, n=8) # 'n' is ignored for edge list with vertex names
plot(g1)
g1[]
g1
V(g1)
V(g1)$name
E(g1)


### chunk 2
# Create a graph with 10 or 100 nodes and directed (by default):

g2 <- make_graph(c(2,1, 3,4, 8,10, 5,4, 6,8), n = 100) 
plot(g2) 
g2
length(E(g2))/(length(V(g2))*(length(V(g2))-1))

### chunk 3
# Create a graph with named vertices

g3 <- make_graph(c("Jill","John", "Jane","John", "Jane","Jill"))

plot(g3)

# Let's modify some esthetical properties of the network 

plot(g3, edge.arrow.size=0.5, vertex.color="blue", vertex.size=15, 
     vertex.frame.color="red", vertex.label.color="black", 
     vertex.label.cex=2, vertex.label.dist=4, edge.curved=0.4) 


### chunk 4
# Small graphs can also be generated with the following descriptions 
# and using the graph_from_literal() function:
# - for undirected tie,
# +- or -+ for directed ties pointing left and right,
# ++ for a symmetric tie, 
# ":" for sets of vertices. 

plot(graph_from_literal(a-----b, b-c)) # the number of dashes does not matter
plot(graph_from_literal(a-+b, b+-c))
plot(graph_from_literal(a:b:c -- a:d))


### chunk 5
# Create a graph with the following instruction and examine it

g4 <- make_graph(c("John", "Jim", "Jim", "Jack", "Jim", "Jack", "John", "John"), 
            isolates=c("Jesse", "Janis", "Jennifer", "Justin"))#, directed=F)
plot(g4)
g4
E(g4) # The edges of the object
V(g4) # The vertices of the object
#adjacency matrix
g4[] 

#attributes
V(g4)$name # automatically generated when we created the network with named vertices.
V(g4)$sex <- c("male", "male", "male", "male", "female", "female", "male") # add node attribute,
# add Edge attribute type and assign "email" to all edges
E(g4)$type <- "email" 
E(g4)$type
# add Edge attribute weight, setting all existing edges to 10
E(g4)$weight <- 10   
# add the name of the graph
g4$name <- 'People'

# Examine the attributes
g4
edge_attr(g4)
vertex_attr(g4)
edge_attr_names(g4)
vertex_attr_names(g4)


### chunk 6
# Another way to set attributes 

g4 <- set_graph_attr(g4, "name", "Email Network")
g4 <- set_graph_attr(g4, "net attribute", "whichever")
#inspect attributes and their names
graph_attr(g4)
graph_attr_names(g4)
g4

# Delete attributes

g4 <- delete_graph_attr(g4, "net attribute")
graph_attr(g4)

# Plot the network using the gender attributes to distinguish nodes with different colors
# and setting sizes of the edges proportional (of 0.02) to their weights

plot(g4, edge.arrow.size=.02*E(g4)$weight, vertex.label.color="black", vertex.label.dist=3,
     vertex.color=c( "pink", "skyblue")[1+(V(g4)$sex=="male")]) 


### chunk 7 
# The graph g4 has two edges going from Jim to Jack, and a loop from John to himself. 
# We can simplify the graph removing loops and multiple edges between the same nodes. 
# Use simplify() and edge.attr.comb()=c(weight="sum", type="ignore") to indicate 
# how edge attributes are to be combined.
# Possible options include: sum, mean, prod (product) or min, max, first/last 
# (selects the first/last edge's attribute). The option "ignore" says the 
# attribute should be disregarded and dropped. 

edge_attr(g4)
is_simple(g4)
g4s <- simplify(g4, remove.multiple=T, remove.loops=T, 
                edge.attr.comb=c(weight="sum", type="ignore"))

#inspect g4s structure
g4s
E(g4s)
V(g4s)


#explore g4s vertex and edge attributes
vertex_attr(g4s)
edge_attr(g4s)

#plot g4s
plot(g4s)



#################################################################################################


#Relevant network models
rm(list = ls())

### chunk 8 
# Empty graph

eg <- make_empty_graph(40) #by default directed = TRUE
V(eg)$name
E(eg)

plot(eg, vertex.size=10)#, vertex.label=NA)

#add four edges=c(1,40, 2,30, 3,20, 4,10)
eg<-add_edges(eg, edges=c(1,40, 2,30, 3,20, 4,10)) #directed edges

plot(eg, vertex.size=10, edge.arrow.size=0.2, vertex.label.cex=0.8)

eg
eg[]

# Fully-connected graph

fg <- make_full_graph(20, directed=T) #by default directed is FALSE!!, loops = FALSE

plot(fg, vertex.size=10, vertex.label=NA)

length(V(fg)) #i.e.20
length(E(fg)) == (20*19) # if directed = FALSE: (20*19)/2

distances(fg)
mean_distance(fg, directed=F) #see unconnected parameter
transitivity(fg, type='local') #or clustering coefficient
degree(fg, mode='out')
betweenness(fg)

  
# Simple star graph

st <- make_star(40) #directed by default

plot(st, vertex.size=10, vertex.label=NA) 
degree(st)
degree_distribution(st)
degree_distribution(st,cumulative = T)
plot(degree_distribution(st), xlab='degree', x=0:max(degree(st)), type = "b")# by default cumulative = FALSE
abline(h = 0, col = "red", lty = 2)
plot(degree_distribution(st,cumulative = T), xlab='degree', x=0:max(degree(st)), type = "b")#,type = "p" by default
abline(h = 0, col = "red", lty = 2)

# Tree graph

tr <- make_tree(40, children=3, mode="undirected") #children!=degree 

plot(tr, vertex.size=10, vertex.label=NA) 

transitivity(tr, type='global') #clustering coefficient
degree(tr)
plot(x=0:max(degree(tr)), degree_distribution(tr), xlab='degree', type='b' )
abline(h = 0, col = "red", lty = 2)


# Ring graph

rn <- make_ring(40) #undirected by default
plot(rn, vertex.size=10, vertex.label=NA)
degree(rn)

plot(make_lattice(40,nei=2, periodic= T))
make_lattice(40,nei=2, periodic= T)[]


# Erdos-Renyi random graph model

er <- sample_gnm(n=100, m=500)  #undirected by default #what if n=100, m=2000?
p<-length(E(er))/(length(V(er))*(length(V(er))-1)/2) # m/(n(n-1)/2)
p
plot(er, vertex.size=6, vertex.label=NA)
E(er)
degree(er) 
plot(x=0:max(degree(er)), degree_distribution(er), xlab='degree', type='b')
abline(h = 0, col = "red", lty = 2)
2*length(E(er))/(length(V(er))) # average degree

# Watts-Strogatz small-world model

#let's start from the regular ring lattice
# nei stands for how many jumps at the neighbours
# dim stands for how we index the nodes
rl <- sample_smallworld(dim=1, size=100, nei=2, p=0) # p=0 for regular lattice
plot(rl, vertex.size=6, vertex.label=NA, edge.curved=0.4)#, layout=layout_in_circle)
degree(rl) #mode='all': 2nei=4 
plot(x=0:max(degree(rl)), degree_distribution(rl), xlab='degree', type='b')
abline(h = 0, col = "red", lty = 2)

#Transitivity measures the probability that the adjacent vertices of a vertex are connected. 
#This is sometimes also called the clustering coefficient
transitivity(rl, type='local')  #(3m-3)/(4m-2)
transitivity(rl, type='global')
distances(rl)
mean_distance(rl) #≈size/4m


#random network
ern <- sample_smallworld(dim=1, size=100, nei=2, p=1) # p=1 for random network
degree(ern)
plot(x=0:max(degree(ern)), degree_distribution(ern), xlab='degree', type='b')
abline(h = 0, col = "red", lty = 2)
length(E(ern))
mean(degree(ern)) #2E/N=2m

plot(ern, vertex.size=6, vertex.label=NA, layout=layout_in_circle)

transitivity(ern, type='global')
mean_distance(ern)

#small-world model
sw <- sample_smallworld(dim=1, size=100, nei=2, p=0.1)
plot(sw, vertex.size=6, vertex.label=NA, layout=layout_in_circle)
degree(sw)
plot(x=0:max(degree(sw)), degree_distribution(sw), xlab='degree' , type='b')
abline(h = 0, col = "red", lty = 2)

mean(degree(sw)) 
transitivity(sw, type='local')
transitivity(sw, type='global')
mean_distance(sw)



# Barabasi-Albert preferential attachment model for scale-free networks
# power=1: linearly proportional to the degree of a node
ba <- sample_pa(n=100, power=1, m=1, directed=F) #directed = TRUE by default

plot(ba, vertex.size=6, vertex.label=NA)
E(ba)
V(ba)
degree(ba)
plot(x=0:max(degree(ba)), degree_distribution(ba), xlab='degree', type='p' )
abline(h = 0, col = "red", lty = 2)
plot(x=0:max(degree(ba)), degree_distribution(ba, cumulative = TRUE), xlab='degree' , type='p')
abline(h = 0, col = "red", lty = 2)
abline(v = 0, col = "red", lty = 2)

#centrality measures
centr_clo(ba, mode = "all")$res
centr_betw(ba, directed = FALSE)$res
centr_eigen(ba, directed = FALSE)$vector

### chunk 9
# Rewiring of a graph

rn.rewired <- rewire(rn, each_edge(prob=0.5))

plot(rn.rewired, vertex.size=10 , layout=layout_in_circle, vertex.label=NA)

rn.neigh = connect(rn, 3)  #specifying the max distance
degree(rn.neigh)
plot(rn.neigh, vertex.size=8, vertex.label=NA) 
rn.neigh[]

