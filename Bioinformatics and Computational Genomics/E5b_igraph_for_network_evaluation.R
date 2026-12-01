#----------------------------------------------------------------------------------------------------------#

### chunk 10
# Set the working directory to the folder containing the data files:
rm(list = ls())
setwd("~/Desktop/HPCE/hpcengineering/Bioinformatics\ and\ Computational\ Genomics")
library(igraph)

# DATASET:

nodes <- read.csv("Dataset-Example-NODES.csv", header=T, as.is=T)
links <- read.csv("Dataset-Example-EDGES.csv", header=T, as.is=T)

# Examine the data

head(nodes)
head(links)
nrow(nodes); length(unique(nodes$id))
nrow(links); nrow(unique(links[,c("from", "to")])) #see row #8 and #9


# Notice that there are more links than unique from-to combinations. 
# That means we have cases in the data where there are multiple links between the 
# same two nodes. We can collapse all links of the same type between the same two
# nodes by summing their weights, using aggregate() by "from", "to", and "type". 
# We do not use simplify() here so as not to collapse different link types. 

# We aggregate the links, summing the weights (third column) when everything except the third column is the same (grouped by)
links <- aggregate(x=links[,3], by=links[,-3], sum) #third column wrt all the others

View(links)

links <- links[order(links$from, links$to), ]
nrow(links); nrow(unique(links[,c("from", "to")]))

colnames(links)[4] <- "weight"
rownames(links) <- NULL


### chunk 11

net <- graph_from_data_frame(d=links, vertices=nodes, directed=T) #directed by default
class(net) 
V(net)$name #id values in first column of nodes are interpreted as node names 
V(net)$media
net 

colnames(nodes)[4]<-'type' 
colnames(nodes)
net <- graph_from_data_frame(d=links, vertices=nodes, directed=T) #directed by default
net #multi-mode network
# B in DNWB stands for bipartite, but it just means that edges are typed


# Examine the attributes
edge_attr(net)
vertex_attr(net)
graph_attr(net)
net <- set_graph_attr(net, "name", "Media interactions")
graph_attr(net)

##NETWORK EVALUATION

### chunk 12
# Density
# The proportion of present edges out of all possible edges in the network

edge_density(net, loops=F)
length(E(net))==ecount(net)
ecount(net)/(vcount(net)*(vcount(net)-1)) # net is a directed network

net1<-as_undirected(net, mode = "collapse") # 'collapse' add ONE undirected edge for each pair of connected nodes
edge_density(net1, loops=F)
2*ecount(net1)/(vcount(net1)*(vcount(net1)-1)) # net1 is a undirected network

# Diameter (longest geodesic distance)
# Note that edge weights are used by default, unless set to NA.

diameter(net, directed=F, weights=NA) #to ignore directions and weights
diam <- get_diameter(net, directed=F, weights=NA)
diam
diameter(net, directed=F) #edge weights are used by default
diam <- get_diameter(net, directed=F)
diam
diameter(net, directed=T)
diam <- get_diameter(net, directed=T) # by default unconnected = TRUE
diam

# Note: vertex sequences asked to behave as vectors produce numeric index of nodes

class(diam) #vertex sequence
names(diam)
as.vector(diam) #positions of corresponding nodes
E(net, path=diam) # let's specify a path
E(net, path=diam)$weight 


# Color nodes along the diameter

vcol <- rep("green", vcount(net))
vcol[diam] <- "gold"
vcol
ecol <- rep("red", ecount(net))
E(net, path=diam) #finds edges along a path, here 'diam'
ecol[E(net, path=diam)] <- "blue" 
table(ecol)

plot(net, vertex.color=vcol, edge.color=ecol, edge.arrow.mode=2, edge.arrow.size=0.5)

# Node degrees
# 'degree' has a mode of 'in' for in-degree, 'out' for out-degree,
# and 'all' or 'total' for total degree. 

deg <- degree(net, mode="all")
deg
#plot(net, vertex.size=degree(net, mode = 'all')*3, edge.arrow.size=0.5, main="Hubs")
plot(net, vertex.size=deg*3, edge.arrow.size=0.5, main="Hubs")
table(deg)
hist(deg, breaks=1:vcount(net)-1, main="Histogram of node degrees")


# Degree distribution

deg.dist <- degree_distribution(net, cumulative=T, mode="all")
plot(x=0:max(deg), y=deg.dist, pch=19, cex=1.2, col="orange", xlab="Degree", ylab="Cumulative Frequency", type='b')
#abline(h = 0.1, col = "blue", lty = 2)



# Centrality measures and graph-level centralization
# Degree (number of edges)

degree(net, mode="in")
centr_degree(net, mode="in", normalized=T) # by default loops = T
# Centralization computes and sums up the differences of centrality between the most 
# central node and any other node; it increases if there are high differences in centrality.
# It is normalized against its theoretical max, i.e. the centralization of the most
# centralized version of the network (e.g. a star graph for degree centrality)

# for loops = T 
# star center has a in-degree of N (self-loop included) while all the others an in-degree of 0 (only out-degree of 1),
# so the differences are N-0=N for the N-1 source nodes different from the center
max<-((vcount(net)-1)*(vcount(net)-1)) # theoretical max for loops = T 
max
centr_degree(net, mode="in", normalized=T) # by default loops = T
st <- make_star(17, "in")
st <- add_edges(st, c(1,1))
plot(st)
centr_degree(st, mode="in", normalized=T, loops = T)


# for loops = F 
# star center has a in-degree of N-1 (no self loop) and all the others a in-degree of 0 
# (only out-degree of 1), so each difference is N-1 for the N-1 source nodes different from the center
centr_degree(net, mode="in", normalized=T, loops=F)
max<-(vcount(net)-1)*(vcount(net)-1) # theoretical max for loops = F
max
st <- make_star(17, "in")
centr_degree(st, mode="in", normalized=T, loops = F)


# for loops = T and all-degree!
# star center has a all-degree of 2N (considering also a self-loop) while all the others 
# have an all-degree of 2 (in/out-degree of 1), so each difference is 2N-2 for the N-1 source nodes different from the center
centr_degree(net, mode="all", normalized=T, loops = T) # net is still directed
max<-(2*(vcount(net))-2)*(vcount(net)-1)
max
st <- make_star(17, "mutual")
st <- add_edges(st, c(1,1))
centr_degree(st, mode="all", normalized=T, loops = T)


# for loops = F and all-degree!
# star center has a all-degree of 2(N-1) = 2N-2 while all the others 
# have an all-degree of 2 (in/out-degree of 1), so each difference is 2N-4 for the N-1 source nodes 
centr_degree(net, mode="all", normalized=T, loops = F) # net is still directed
max<-(2*(vcount(net))-4)*(vcount(net)-1)
max
st <- make_star(17, "mutual")
centr_degree(st, mode="all", normalized=T, loops = F)


# Closeness centrality (based on distance to others in the graph)
# Inverse of the node's average geodesic distance to other nodes in the network

closeness(net, mode="all", normalized = T) # weights used by default
closeness(net, mode="all", weights=NA, normalized = T) 
centr_clo(net, mode="all", normalized=T) # weights are NOT used by default


# Eigenvector centrality (proportional to the sum of neighbour's centrality)
# Values of the first eigenvector of the graph adjacency matrix

eigen_centrality(net, directed=T, weights=NA)$vector # weights used by default
centr_eigen(net, directed=T, normalized=T)$vector 
centr_eigen(net, directed=T, normalized=T)$centralization 
centr_eigen(net, directed=T, normalized=T)$theoretical_max 


# Betweenness centrality (based on a broker position connecting others)
# (Number of geodesics that pass through the node or the edge)

betweenness(net, directed=T, weights=NA)
centr_betw(net, directed=T, normalized=T)
edge_betweenness(net, directed=T, weights=NA)

###############################################################################

# Average path length 
# The mean of the shortest distance between each pair of nodes in the network 
# (in both directions for directed graphs). 

mean_distance(net, directed=T) # by default with edge weights
mean_distance(net, directed=T, weights=NA) # ignore edge weights
mean_distance(net, directed=F) # with edge weights but no direction

### chunk 13
# We can also find the length of all shortest paths in the graph

distances(net) # by default with edge weights
distances(net, weights=NA) # ignore weights
distances(net, algorithm = 'unweighted') # ignore weights


# We can extract the distances to a node or set of nodes we are interested in.
# Here, we will get the distance from New York Times to every other media.

dist.from.NYT <- distances(net, v=V(net)[media=="NY Times"], to=V(net))#, weights=NA)
dist.from.NYT

# Set colors to plot the distances

oranges <- colorRampPalette(c("dark red", "gold")) # colorRampPalette returns a function to define a palette
col <- oranges(max(dist.from.NYT)+1) # oranges returns a given number of color shades
col # color vector with up to 27 different shades for different distances
col <- col[dist.from.NYT+1] # extract a subset of colors, one for each node based on distance from NYT (indexing starts from 1 in R)
length(col)

plot(net, vertex.color=col, vertex.label=dist.from.NYT, edge.arrow.size=0.5, 
     vertex.label.color="white") #vertex.label=V(net)$media

# We can also find the shortest path between specific nodes,
# here between MSNBC and the New York Post

news.path <- shortest_paths(net, 
                            from = V(net)[media=="MSNBC"], 
                            to = V(net)[media=="New York Post"],
                            output = "both") # both path nodes and edges
news.path$vpath
news.path$epath

# Generate edge color variable to plot the path

ecol <- rep("green", ecount(net))
ecol[unlist(news.path$epath)] <- "orange"

# Generate edge width variable to plot the path

ew <- rep(2, ecount(net))
ew[unlist(news.path$epath)] <- 4

# Generate node color variable to plot the path

vcol <- rep("red", vcount(net))
vcol[unlist(news.path$vpath)] <- "gold"

#Plot the net highlighting the path

plot(net, vertex.color=vcol, edge.color=ecol,
     edge.width=ew, edge.arrow.mode=0, vertex.label=V(net)$media)

# Identify the edges going into or out of a vertex, for instance the Wall Street Journal.
# For a single node, use 'incident()', for multiple nodes use 'incident_edges()'

inc.edges <- incident(net, V(net)[media=="Wall Street Journal"], mode="all")
inc.edges

# Set colors to plot the selected edges.

ecol <- rep("green", ecount(net))
ecol[inc.edges] <- "orange"
vcol <- rep("red", vcount(net))
vcol[V(net)$media=="Wall Street Journal"] <- "gold"
plot(net, vertex.color=vcol, edge.color=ecol, vertex.label=V(net)$media)

# We can also easily identify the immediate neighbors of a vertex, say Wall Street Journal.
# The 'neighbors()' function finds all nodes one step out from the focal actor.
# To find the neighbors for multiple nodes, use 'adjacent_vertices()'.
# To find node neighborhoods going more than one step out, use function 'ego()'
# with parameter 'order' set to the number of steps out to go from the focal node(s).

neigh.nodes <- neighbors(net, V(net)[media=="Wall Street Journal"], mode="all")
neigh.nodes

# Set colors to plot the neighbors

vcol[neigh.nodes] <- "green"
plot(net, vertex.color=vcol, edge.color=ecol, vertex.label=V(net)$media)

# Another way to select edges from newspapers to online sources

E(net)[ V(net)[type=="Newspaper"] %->% V(net)[type=="Online"]]

