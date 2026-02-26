#pragma once

#include<iostream>

// len: the length of array
template <typename T>
void prefixSumSingle(T *array, int len)
{
  for(int i=1 ; i< len; i++)
  {
    array[i] += array[i-1];
  }
}

template <typename T>
void prefixSum(T *in_out, T *sum, T *workspace)
{
  int nthreads = omp_get_num_threads();
  int tid = omp_get_thread_num();

  workspace[tid + 1] = *in_out;

#pragma omp barrier
#pragma omp master
  {
    workspace[0] = 0;
    int i;
    for (i = 1; i < nthreads; i++) {
      workspace[i + 1] += workspace[i];
    }
    *sum = workspace[nthreads];
  }
#pragma omp barrier

  *in_out = workspace[tid];
}

template <typename T>
void prefixSumMultiple(T *in_out, T *sum, int n, T *workspace)
{
  int nthreads = omp_get_num_threads();
  int tid = omp_get_thread_num();

  int i;
  for (i = 0; i < n; i++) {
    workspace[(tid + 1)*n + i] = in_out[i];
  }

#pragma omp barrier
#pragma omp master
  {
    for (i = 0; i < n; i++) {
      workspace[i] = 0;
    }

    int t;
    // assuming n is not so big, we don't parallelize this loop
    for (t = 1; t < nthreads; t++)
    {
      for (i = 0; i < n; i++) {
        workspace[(t + 1)*n + i] += workspace[t*n + i];
      }
    }

    for (i = 0; i < n; i++) {
      sum[i] = workspace[nthreads*n + i];
    }
  }
#pragma omp barrier

  for (i = 0; i < n; i++) {
    in_out[i] = workspace[tid*n + i];
  }
}


template <typename K, typename V>
void quicksort_pair(K *idx, V *w, int left, int right)
{
    if (left >= right)
        return;

    std::swap(idx[left], idx[left + (right - left) / 2]);
    std::swap(w[left], w[left + (right - left) / 2]);

    int last = left;
    for (int i = left + 1; i <= right; i++)
    {
        if (idx[i] < idx[left])
        {
            ++last;
            std::swap(idx[last], idx[i]);
            std::swap(w[last], w[i]);
        }
    }

    std::swap(idx[left], idx[last]);
    std::swap(w[left], w[last]);

    quicksort_pair(idx, w, left, last - 1);
    quicksort_pair(idx, w, last + 1, right);
}
// void quicksort(int *idx, double *w, int left, int right)
// {

// }

