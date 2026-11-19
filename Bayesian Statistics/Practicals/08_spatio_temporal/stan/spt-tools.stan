
// Computes Spatial covariance kernel
matrix cov_exp(matrix coords, real phi) {
    int N = dims(coords)[1];
    matrix[N,N] dist;
    for (i in 1:N) {
        for(j in i:N) {
            dist[i,j] = distance(coords[i], coords[j]);
            dist[j,i] = dist[i,j];
        }
    }
    return exp(-phi * dist);
}

// Computes Temporal covariance kernel
matrix cov_time(int T, real rho_t) {
    matrix[T,T] cov;
    for (i in 1:T) {
        for(j in i:T) {
            cov[i,j] = rho_t^abs(i-j);
            cov[j,i] = cov[i,j];
        }
    }
    return (1/(1-rho_t^2)) * cov;
}

// Computes kronecker product between vectors
vector kron_prod(vector A, vector B){
    int N = size(A);
    int P = size(B);
    vector[N*P] kron;
    for (i in 1:N) {
        kron[((i-1)*P+1):i*P] = A[i] * B;
    }
    return kron;
}

