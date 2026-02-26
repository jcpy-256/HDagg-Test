
#include <csv_utils.h>
#include <iostream>
#include <map>
// #include <metis_interface.h>
#include <omp.h>
#include <sparse_io.h>
#include <test_utils.h>
#include <sys/time.h>
#include "SPM.hpp"
// #include "IC0_runtime.hpp"
#include "ICCG_runtime.hpp"

// using namespace sym_lib;
using Scheduler::SchedulerHDagg;
// using Scheduler::sparse_dot_product;

// 定义检查 sparse_status_t 的宏
#define CHECK_MKL_SPARSE(status)                                          \
  do                                                                      \
  {                                                                       \
    sparse_status_t _status = (status);                                   \
    if (_status != SPARSE_STATUS_SUCCESS)                                 \
    {                                                                     \
      fprintf(stderr, "MKL sparse error at %s:%d: ", __FILE__, __LINE__); \
      switch (_status)                                                    \
      {                                                                   \
      case SPARSE_STATUS_NOT_INITIALIZED:                                 \
        fprintf(stderr, "SPARSE_STATUS_NOT_INITIALIZED\n");               \
        break;                                                            \
      case SPARSE_STATUS_ALLOC_FAILED:                                    \
        fprintf(stderr, "SPARSE_STATUS_ALLOC_FAILED\n");                  \
        break;                                                            \
      case SPARSE_STATUS_INVALID_VALUE:                                   \
        fprintf(stderr, "SPARSE_STATUS_INVALID_VALUE\n");                 \
        break;                                                            \
      case SPARSE_STATUS_EXECUTION_FAILED:                                \
        fprintf(stderr, "SPARSE_STATUS_EXECUTION_FAILED\n");              \
        break;                                                            \
      case SPARSE_STATUS_INTERNAL_ERROR:                                  \
        fprintf(stderr, "SPARSE_STATUS_INTERNAL_ERROR\n");                \
        break;                                                            \
      case SPARSE_STATUS_NOT_SUPPORTED:                                   \
        fprintf(stderr, "SPARSE_STATUS_NOT_SUPPORTED\n");                 \
        break;                                                            \
      default:                                                            \
        fprintf(stderr, "Unknown error (%d)\n", _status);                 \
        break;                                                            \
      }                                                                   \
      /* 可以选择在此处退出程序或执行其他错误处理 */                      \
      /* exit(EXIT_FAILURE); */                                           \
    }                                                                     \
  } while (0)

enum PCG_TYPE
{
  PCG_REF,
  PCG_MKL,
  PCG_HDagg,
  PCG_OMP,
};

inline double sparse_dot_product(int l1, int u1, int l2, int u2, const int *indices, const double *data)
{
  double result = 0.0;
  while (l1 < u1 && l2 < u2)
  {
    if (indices[l1] == indices[l2]) // matching column?
      result += data[l1++] * data[l2++];
    else if (indices[l1] < indices[l2]) // else proceed until we find matching columns
      l1++;
    else
      l2++;
  }
  return result;
}

static inline double getCurrentTimeMilli()
{
  struct timeval time;

  gettimeofday(&time, NULL);
  return (double)(time.tv_sec * INT64_C(1000) + 1.0 * time.tv_usec / 1000);
}

void dcsrmv(const int m, const double *a, const int *ia, const int *ja, const double *x, double *y, const double alpha, const double beta)
{
  const int *rowptr = ia;
  const int *colidx = ja;
  const double *val = a;

#pragma omp parallel for schedule(static)
  for (int i = 0; i < m; i++)
  {
    double sum = 0.0;
    for (int j = rowptr[i]; j < rowptr[i + 1]; j++)
    {
      sum += val[j] * x[colidx[j]];
    }
    y[i] = alpha * sum + beta * y[i];
  }
}

/**
 * Ax = y
 */
void spmv_omp(const CSR &A, const double *x, double *&y)
{
  const int m = A.m;
  const int n = A.n;
  const int nnz = A.nnz;
  const int *rowptr = A.p;
  const int *colidx = A.i;
  const double *val = A.x;

#pragma omp parallel for
  for (int i = 0; i < m; i++)
  {
    double sum = 0.0;
    for (int j = rowptr[i]; j < rowptr[i + 1]; j++)
    {
      sum += val[j] * x[colidx[j]];
    }
    y[i] = sum;
  }
}

double dot(const double x[], const double y[], int len)
{
  double sum = 0;
#pragma omp parallel for reduction(+ : sum)
  for (int i = 0; i < len; ++i)
  {
    sum += x[i] * y[i];
  }
  return sum;
}

double norm(const double x[], int len)
{
  return sqrt(dot(x, x, len));
}

// w = a*x + b*y
void waxpby(int n, double w[], double alpha, const double x[], double beta, const double y[])
{
  if (1 == alpha)
  {
    if (1 == beta)
    {
#pragma omp parallel for
      for (int i = 0; i < n; ++i)
      {
        w[i] = x[i] + y[i];
      }
    }
    else if (-1 == beta)
    {
#pragma omp parallel for
      for (int i = 0; i < n; ++i)
      {
        w[i] = x[i] - y[i];
      }
    }
    else
    {
#pragma omp parallel for
      for (int i = 0; i < n; ++i)
      {
        w[i] = x[i] + beta * y[i];
      }
    }
  }
  else if (1 == beta)
  {
#pragma omp parallel for
    for (int i = 0; i < n; ++i)
    {
      w[i] = alpha * x[i] + y[i];
    }
  }
  else if (-1 == alpha)
  {
    if (0 == beta)
    {
#pragma omp parallel for
      for (int i = 0; i < n; ++i)
      {
        w[i] = -x[i];
      }
    }
    else
    {
#pragma omp parallel for
      for (int i = 0; i < n; ++i)
      {
        w[i] = beta * y[i] - x[i];
      }
    }
  }
  else if (0 == beta)
  {
#pragma omp parallel for
    for (int i = 0; i < n; ++i)
    {
      w[i] = alpha * x[i];
    }
  }
  else
  {
#pragma omp parallel for
    for (int i = 0; i < n; ++i)
    {
      w[i] = alpha * x[i] + beta * y[i];
    }
  }
}

/**
 * @note: solve Ay = b, and the matrix A is a lower triangular matrix, which elements in each row is ordered by column idx. Notably, the
 * diagonal element is not separately stored in diag array, but in values array
 * @param A: the lower triangular matrix
 * @param y: the solution vector
 * @param b: the right-hands vector
 */
void lower_csr_trsv_serial(const CSR &A, double *y, const double *b)
{
  // int base = A.getBase();
  const int *rowptr = A.p;
  const int *colidx = A.i;
  const double *values = A.x;

  for (int i = 0; i < A.m; ++i)
  {
    double sum = 0.0;
    for (int j = rowptr[i]; j < rowptr[i + 1] - 1; ++j)
    {
      sum += values[j] * y[colidx[j]];
    }
    y[i] = (b[i] - sum) / values[rowptr[i + 1] - 1];
  } // for each row
}

/**
 * @note: solve Ay = b, and the matrix A is a upper triangular matrix, which elements in each row is ordered by column idx. Notably, the
 * diagonal element is not separately stored in diag array, but in values array
 * @param A: the upper triangular matrix
 * @param y: the solution vector
 * @param b: the right-hands vector
 */
void upper_csr_trsv_serial(const CSR &A, double *y, const double *b)
{
  const int *rowptr = A.p;
  const int *colidx = A.i;
  const double *values = A.x;

  for (int i = A.m - 1; i >= 0; --i)
  {
    double sum = 0.0;
    for (int j = rowptr[i] + 1; j < rowptr[i + 1]; ++j)
    {
      sum += values[j] * y[colidx[j]];
    }
    y[i] = (b[i] - sum) / values[rowptr[i]];
  } // for each row
}

//=============================== Up looking Looking ==============================
void spic0_csr_uL_serial(const CSR *A, double *lu, const int *diagptr)
{
  const int n = A->n;
  const int *rowptr = A->p;
  const int *colidx = A->i;
  // const int *diagptr = A->diagptr;
  const double *values = A->x;

  // bool finish_flag = true;
  for (int i = 0; i < n; ++i)
  {
    for (int k = rowptr[i]; k < diagptr[i]; ++k)
    {
      const int j = colidx[k]; // column
      double dp = sparse_dot_product(
          rowptr[i], diagptr[i], // i-th row minus diagonal
          rowptr[j], diagptr[j], // j-th row minus diagonal
          colidx, lu);

      const double A_ij = values[k];

      // below diagonal?
      const double L_jj = lu[diagptr[j]]; // diagonal is last entry of j-th row
      // assert(fabs(L_jj) > 1.0 - 16);
      //    /
      assert(L_jj > 1.0e-10);
      assert(std::isnan(dp) == false);
      assert(std::isnan(A_ij) == false);
      assert(std::isnan(A_ij - dp) == false);
      assert(std::isnan(L_jj) == false);

      assert(std::isinf(dp) == false);
      assert(std::isinf(A_ij) == false);
      assert(std::isinf(A_ij - dp) == false);
      assert(std::isinf(L_jj) == false);
      lu[k] = (A_ij - dp) / L_jj;
      assert(std::isnan(lu[k]) == false);
      assert(std::isinf(lu[k]) == false);
      // }/
    }

    // update diagonal element
    double dv = sparse_dot_product(
        rowptr[i], diagptr[i], // i-th row minus diagonal
        rowptr[i], diagptr[i], // j-th row minus diagonal
        colidx, lu);
    const double A_ii = values[diagptr[i]];
    // assert(A_ii - dv >= 0);
    if (A_ii - dv > 0)
    {
      assert(std::isnan(A_ii - dv) == false);
      assert(std::isinf(A_ii - dv) == false);
      lu[diagptr[i]] = std::sqrt(A_ii - dv);
      assert(std::isnan(lu[diagptr[i]]) == false);
      assert(std::isinf(lu[diagptr[i]]) == false);
    }
  }
}

//=============================== Up looking Looking ==============================
void spic0_csr_uL_levelset(const CSR *A, double *lu, const int *diagptr)
{

  using SPM::DAG, SPM::LevelSet;
  using SPM::DAG_MAT;

  assert(diagptr);
  const int nnz = A->nnz;
  const int m = A->m;
  const int n = A->n;
  const int *rowptr = A->p;
  const int *colidx = A->i;
  // const int *diagptr = A->diagptr;
  double *values = A->x;

  if (m != n)
  {
    throw std::runtime_error("this matrix is not a square matrix");
  }
  std::vector<int> colIdxMapping(n, -1);

  // construct DAG by lower triangular part of matrix A
  // traverse CSR A to get the non-zero number in lower triangular
  int lower_nnz = 0;
  for (int i = 0; i < m; i++)
  {
    lower_nnz += diagptr[i] - rowptr[i] + 1;
  }
  printf("lower triangular part has %d nnz\n", lower_nnz);

  DAG *ilu0DAG = new DAG(m, lower_nnz, DAG_MAT::DAG_CSR);
  ilu0DAG->DAG_ptr[0] = 0;
  for (int i = 0; i < m; i++)
  {
    ilu0DAG->DAG_ptr[i + 1] = ilu0DAG->DAG_ptr[i] + diagptr[i] - rowptr[i] + 1;
    std::copy(colidx + rowptr[i], colidx + diagptr[i] + 1, ilu0DAG->DAG_set.begin() + ilu0DAG->DAG_ptr[i]);
  }
  printf("DAG ptr back is %d\n", ilu0DAG->DAG_ptr.back());

  assert(ilu0DAG->DAG_ptr.back() == lower_nnz);
  assert(ilu0DAG->DAG_set.back() == m - 1);

  LevelSet *levelset = new LevelSet();
  ilu0DAG->findLevelsPostOrder(levelset);
#ifndef NDEBUG
  LevelSet *levelsetVf = new LevelSet();
  ilu0DAG->findLevels(levelsetVf);
  bool check = levelset->equal(*levelsetVf);
  fflush(stdout);
  assert(check);
  delete levelsetVf;
#endif

  // *************** IC0 LevelSet implementation *********************
  int nlevels = levelset->getLevels();
  int *level_ptr = levelset->level_ptr;
  int *permToOrig = levelset->permToOrig;
  int nthread = omp_get_max_threads();

  printf("nlevels: %d\n", nlevels);
#pragma omp parallel
  {
    int tid = omp_get_thread_num();
    for (int l = 0; l < nlevels; l++)
    {
      int start = level_ptr[l];
      int end = level_ptr[l + 1];

#pragma omp for schedule(static)
      for (int s = start; s < end; s++)
      {
        int i = permToOrig[s];
        for (int k = rowptr[i]; k < diagptr[i]; k++) // processing only lower triangular part
        {
          const int j = colidx[k]; // column
          double dp = sparse_dot_product(
              rowptr[i], diagptr[i], // i-th row minus diagonal
              rowptr[j], diagptr[j], // j-th row minus diagonal
              colidx, lu);
          const double A_ij = values[k];
          // below diagonal?
          const double L_jj = lu[diagptr[j]]; // diagonal is last entry of j-th row
          assert(L_jj > 1.0e-16);
          assert(std::isnan(dp) == false);
          assert(std::isnan(A_ij) == false);
          assert(std::isnan(A_ij - dp) == false);
          assert(std::isnan(L_jj) == false);

          assert(std::isinf(dp) == false);
          assert(std::isinf(A_ij) == false);
          assert(std::isinf(A_ij - dp) == false);
          assert(std::isinf(L_jj) == false);
          lu[k] = (A_ij - dp) / L_jj;
          assert(std::isnan(lu[k]) == false);
          assert(std::isinf(lu[k]) == false);
        } // for: rowptr[row] to diagptr[row]
        // update diagonal element
        double dv = sparse_dot_product(
            rowptr[i], diagptr[i], // i-th row minus diagonal
            rowptr[i], diagptr[i], // j-th row minus diagonal
            colidx, lu);
        const double A_ii = values[diagptr[i]];
        if (A_ii - dv > 0)
        {
          assert(std::isnan(A_ii - dv) == false);
          assert(std::isinf(A_ii - dv) == false);
          lu[diagptr[i]] = std::sqrt(A_ii - dv);
          assert(std::isnan(lu[diagptr[i]]) == false);
          assert(std::isinf(lu[diagptr[i]]) == false);
        }

      } // for: traverse node in one level
    } // for: each level
  } // for: omp parallel
}

void pcg_mkl(const CSR *A, const double *b, double *x, const int maxiter, const double tol, std::map<std::string, double> &testMap);

void pcg_ref(const CSR *A, const double *, double *x, const int maxiter, const double tol, std::map<std::string, double> &testMap);

void pcg_hdaggP2P(const CSR *A, const double *b, double *x, const int maxiter, const double tol, const int num_thread, std::map<std::string, double> &testMap);

void IC0_preconditioner(const CSR *A, CSR *&L, CSR *&U, PCG_TYPE type, SchedulerHDagg *scheduler);

int main(int argc, char *argv[])
{

  if (argc < 5)
  {
    fprintf(stderr, "The program need more than three parameters. \n");
    exit(1);
  }

  // int num_test = 100;

  const char *filename = argv[1];
  const int nthread = atoi(argv[2]);
  const char *res_csv = argv[3];
  omp_set_num_threads(nthread);
  int maxiter = atoi(argv[4]);
  double tol = 1.0e-8;


  printf("=======================Preconditioner-CG for Matrix: %s======================\n", filename);

  int base = 0;
  bool isLower = true;
  int *perm;
  // SPM::CSR *csrA = new SPM::CSR((char *)matrix_file, isLower, base);
  SPM::CSR *csrASPM = new SPM::CSR(filename);
  csrASPM->constructDiagPtr();

  int m = csrASPM->m;
  int n = csrASPM->n;
  int nnz = csrASPM->getNnz();
  assert(m == n); // IC0 matrix must is a square matrix

  // convert SPM CSR matrix to
  CSR *csrA = new CSR(m, n, nnz);
  copyVector(csrA->p, csrASPM->rowptr, m + 1);
  copyVector(csrA->i, csrASPM->colidx, nnz);
  copyVector(csrA->x, csrASPM->values, nnz);
  printf("m: %d, n: %d, nnz: %d\n", csrA->m, csrA->n, csrA->nnz);
  printf("%s\n", csrASPM->hasZeroDiag() ? "exist zero diag" : "not exist zero diag");

  delete csrASPM;

  std::string matrix_name = string(filename);
  std::cout << "Starting IC0 Runtime analysis" << std::endl;

  std::vector<std::string> Runtime_headers;
  Runtime_headers.emplace_back("Matrix_Name");
  Runtime_headers.emplace_back("row");
  Runtime_headers.emplace_back("nnz");
  Runtime_headers.emplace_back("iterations");
  Runtime_headers.emplace_back("Algorithm");
  Runtime_headers.emplace_back("Core");
  Runtime_headers.emplace_back("pre_time");
  Runtime_headers.emplace_back("ic_time");
  Runtime_headers.emplace_back("trsv_time");
  Runtime_headers.emplace_back("spmv_time");
  Runtime_headers.emplace_back("iter_time");
  Runtime_headers.emplace_back("total_time");

  std::string delimiter = "/";
  size_t matrix_name_start_pos = matrix_name.find(delimiter) + 1;
  delimiter = ".";
  size_t matrix_name_end_pos = matrix_name.find(delimiter);
  if (argc < 2)
  {
    matrix_name_start_pos = 0;
    matrix_name_end_pos = matrix_name.size();
  }
  std::string Mat_name(matrix_name.begin() + matrix_name_start_pos,
                       matrix_name.begin() + matrix_name_end_pos);
  //   std::string Data_name = "IC0_Final_20";
  std::string Data_name = "../csv/ICCG_HDAGG_O3_" + std::string("thread_") + std::to_string(nthread) + std::string("_iterate") + "_" + std::to_string(maxiter) + "_"+ std::string("_") + argv[3];
  profiling_utils::CSVManager runtime_csv(Data_name, "some address",
                                          Runtime_headers, false);

  double *b = MALLOC(double, csrA->m);
  double *x = MALLOC(double, csrA->m);
  CHECK_POINTER(b);
  CHECK_POINTER(x);
#pragma omp parallel for
  for (int i = 0; i < csrA->m; i++)
  {
    b[i] = 1;
    x[i] = 0.0;
  }



  std::map<std::string, double> testMap;
  testMap["iterations"] = 0.0;
  testMap["pre_time"] = 0.0;
  testMap["ic_time"] = 0.0;
  testMap["trsv_time"] = 0.0;
  testMap["spmv_time"] = 0.0;
  testMap["iter_time"] = 0.0;
  testMap["total_time"] = 0.0;

  // pcg_ref(csrA, b, x, maxiter, tol, testMap);
  // runtime_csv.addElementToRecord(filename, "Matrix_Name");
  // runtime_csv.addElementToRecord(csrA->m, "row");
  // runtime_csv.addElementToRecord(csrA->nnz, "nnz");
  // runtime_csv.addElementToRecord((int)testMap["iterations"], "iterations");
  // runtime_csv.addElementToRecord("Serial", "Algorithm");
  // runtime_csv.addElementToRecord(nthread, "Core");
  // runtime_csv.addElementToRecord(testMap["pre_time"], "pre_time");
  // runtime_csv.addElementToRecord(testMap["ic_time"], "ic_time");
  // runtime_csv.addElementToRecord(testMap["trsv_time"], "trsv_time");
  // runtime_csv.addElementToRecord(testMap["spmv_time"], "spmv_time");
  // runtime_csv.addElementToRecord(testMap["iter_time"], "iter_time");
  // runtime_csv.addElementToRecord(testMap["total_time"], "total_time");
  // runtime_csv.addRecord();

  // 时间重置
  // for (auto it = testMap.begin(); it != testMap.end(); it++)
  // {
  //   it->second = 0.0;
  // }

  pcg_mkl(csrA, b, x, maxiter, tol, testMap);
  runtime_csv.addElementToRecord(filename, "Matrix_Name");
  runtime_csv.addElementToRecord(csrA->m, "row");
  runtime_csv.addElementToRecord(csrA->nnz, "nnz");
  runtime_csv.addElementToRecord((int)testMap["iterations"], "iterations");
  runtime_csv.addElementToRecord("MKL_IMPL", "Algorithm");
  runtime_csv.addElementToRecord(nthread, "Core");
  runtime_csv.addElementToRecord(testMap["pre_time"], "pre_time");
  runtime_csv.addElementToRecord(testMap["ic_time"], "ic_time");
  runtime_csv.addElementToRecord(testMap["trsv_time"], "trsv_time");
  runtime_csv.addElementToRecord(testMap["spmv_time"], "spmv_time");
  runtime_csv.addElementToRecord(testMap["iter_time"], "iter_time");
  runtime_csv.addElementToRecord(testMap["total_time"], "total_time");
  runtime_csv.addRecord();

    // 时间重置
  for (auto it = testMap.begin(); it != testMap.end(); it++)
  {
    it->second = 0.0;
  }

  // pcg_hdaggP2P(csrA, b, x, maxiter, tol, nthread, testMap);
  // runtime_csv.addElementToRecord(filename, "Matrix_Name");
  // runtime_csv.addElementToRecord(csrA->m, "row");
  // runtime_csv.addElementToRecord(csrA->nnz, "nnz");
  // runtime_csv.addElementToRecord((int)testMap["iterations"], "iterations");
  // runtime_csv.addElementToRecord("HDaggP2P_IMPL", "Algorithm");
  // runtime_csv.addElementToRecord(nthread, "Core");
  // runtime_csv.addElementToRecord(testMap["pre_time"], "pre_time");
  // runtime_csv.addElementToRecord(testMap["ic_time"], "ic_time");
  // runtime_csv.addElementToRecord(testMap["trsv_time"], "trsv_time");
  // runtime_csv.addElementToRecord(testMap["spmv_time"], "spmv_time");
  // runtime_csv.addElementToRecord(testMap["iter_time"], "iter_time");
  // runtime_csv.addElementToRecord(testMap["total_time"], "total_time");
  // runtime_csv.addRecord();

  delete csrA;
  return 0;
}

void pcg_hdaggP2P(const CSR *A, const double *b, double *x, const int maxiter, const double tol, const int num_thread, std::map<std::string, double> &testMap)
{
  printf("------------the HDaggP2P optimized PCG !-----------------\n");

  double pre_time = 0, ic_time = 0, trsv_time = 0, spmv_time = 0, iter_time = 0, total_time = 0;
  double *r = MALLOC(double, A->m);
  CHECK_POINTER(r);
  copyVector(r, b, A->m);
  CSR *L, *U;

  total_time -= getCurrentTimeMilli();

  pre_time -= getCurrentTimeMilli();

  // step1. construct schedule
  SchedulerHDagg *scheduler = new SchedulerHDagg(A, true, num_thread);
  scheduler->preprocessing(); // 进行预处理操作

  // step2: MKL SpMV preprocessing
  sparse_matrix_t matrixA;
  struct matrix_descr descA;
  sparse_status_t retA = mkl_sparse_d_create_csr(&matrixA, SPARSE_INDEX_BASE_ZERO, A->m, A->n, A->p, A->p + 1, A->i, A->x);
  descA.diag = SPARSE_DIAG_NON_UNIT;
  descA.mode = SPARSE_FILL_MODE_FULL; // FULL
  descA.type = SPARSE_MATRIX_TYPE_GENERAL;
  retA = mkl_sparse_set_mv_hint(matrixA, SPARSE_OPERATION_NON_TRANSPOSE, descA, 200);
  CHECK_MKL_SPARSE(retA);
  retA = mkl_sparse_set_memory_hint(matrixA, SPARSE_MEMORY_AGGRESSIVE);
  CHECK_MKL_SPARSE(retA);
  retA = mkl_sparse_optimize(matrixA);
  CHECK_MKL_SPARSE(retA);

  pre_time += getCurrentTimeMilli();
  ic_time -= getCurrentTimeMilli();
  IC0_preconditioner(A, L, U, PCG_HDagg, scheduler);
  ic_time += getCurrentTimeMilli();

  // r: r - A * x
  spmv_time -= getCurrentTimeMilli();
  // dcsrmv(A->m, A->values, A->rowptr, A->colidx, x, r, -1, 1);
  mkl_sparse_d_mv(SPARSE_OPERATION_NON_TRANSPOSE, -1.0, matrixA, descA, x, 1.0, r); // r = -Ax + r
  spmv_time += getCurrentTimeMilli();
  double norm0 = norm(r, A->m);
  double rel_err = 1.0;

  double *z = MALLOC(double, A->m);
  double *y = MALLOC(double, A->m);
  CHECK_POINTER(z);
  CHECK_POINTER(y);

  // printf("update residual !\n");
  // fflush(stdout);
  // z = M\r, where M is preconditioner
  // lower_csr_trsv_serial(*L, y, r);
  // upper_csr_trsv_serial(*U, z, y);
  trsv_time -= getCurrentTimeMilli();
  scheduler->runForwardTRSV(L, y, r);
  scheduler->runBackwardTRSV(U, z, y);
  trsv_time += getCurrentTimeMilli();

  // bool check1 = fvectorEqual(y, yb, A->m, 1.0e-10);
  // check1 = fvectorEqual(z, zb, A->m, 1.0e-10);

  double *p = MALLOC(double, A->m);
  copyVector(p, z, A->m); // 搜索方向
  // double rz = dot(r, z, A->m);
  double rz = cblas_ddot(A->m, r, 1, z, 1);
  int k = 1;

  double *Ap = MALLOC(double, A->m);

  iter_time -= getCurrentTimeMilli();
  int stop_iteration = k;
  // iterate
  while (k <= maxiter)
  {
    double old_rz = rz;
    // step 1: spmv
    spmv_time -= getCurrentTimeMilli();
    // spmv_omp(*A, p, Ap); // Ap = A * p
    mkl_sparse_d_mv(SPARSE_OPERATION_NON_TRANSPOSE, 1.0, matrixA, descA, p, 0.0, Ap); // Ap = 1.0 * A*p + 0 * Ap
    spmv_time += getCurrentTimeMilli();

    // step 2: 计算步长 alpha
    // double alpha = old_rz / dot(p, Ap, A->m); // 更新步长
    double alpha = old_rz / cblas_ddot(A->m, p, 1, Ap, 1); // 更新步长

    // step 3: 更新解
    // waxpby(A->m, x, 1, x, alpha, p);
    cblas_daxpby(A->m, alpha, p, 1, 1.0, x, 1);

    // step 4: 更新残差
    // waxpby(A->m, r, 1, r, -alpha, Ap); // r = r - alpha * A * Ap
    cblas_daxpby(A->m, -alpha, Ap, 1, 1.0, r, 1);
    // rel_err = norm(r, A->m) / norm0;
    rel_err = cblas_dnrm2(A->m, r, 1) / norm0;
    if (rel_err < tol)
    // break;
    {
      stop_iteration = k;
    }

    // step 5: 更新预条件残差
    trsv_time -= getCurrentTimeMilli();
    scheduler->runForwardTRSV(L, y, r);
    scheduler->runBackwardTRSV(U, z, y);
    trsv_time += getCurrentTimeMilli();

    // step 6: 更新搜索方向系数
    // rz = dot(r, z, A->m);
    rz = cblas_ddot(A->m, r, 1, z, 1);
    double beta = rz / old_rz; // 确保新的搜索方向和之间的搜索方向关于A共轭

    // step 7: 更新搜索方向
    // waxpby(A->m, p, 1, z, beta, p); // p = z + beta * p
    cblas_daxpby(A->m, 1.0, z, 1, beta, p, 1);
    ++k;
  }
  iter_time += getCurrentTimeMilli();
  total_time += getCurrentTimeMilli();

  // printf("iter = %d rel_err = %g\n", k, rel_err);

  // double spmv_bytes = (k + 1) * (12. * A->getNnz() + (4. + 2 * 8) * A->m);
  // double trsv_bytes = k * (12. * L->getNnz() + 12. * U->getNnz() + (8. + 2 * 4 + 2 * 2 * 8) * L->m);
  // printf("spmv_perf = %g gbps trsv_perf = %g gbps\n", spmv_bytes / spmv_time / 1e9, trsv_bytes / trsv_time / 1e9);
  // delete LU;

  // testMap["iterations"] = k;
  testMap["iterations"] = maxiter;
  testMap["pre_time"] = pre_time;
  testMap["ic_time"] = ic_time;
  testMap["trsv_time"] = trsv_time;
  testMap["spmv_time"] = spmv_time;
  testMap["iter_time"] = iter_time;
  testMap["total_time"] = total_time;

  delete L;
  delete U;

  FREE(r);
  FREE(z);
  FREE(y);
  FREE(p);
  FREE(Ap);
  mkl_sparse_destroy(matrixA);
  printf("------------the HDaggP2P optimized PCG end !-----------------\n");
}

void pcg_mkl(const CSR *A, const double *b, double *x, const int maxiter, const double tol, std::map<std::string, double> &testMap)
{
    // mkl_d_ic

    printf("------------the MKL PCG !-----------------\n");

    double pre_time = 0, ic_time = 0, trsv_time = 0, spmv_time = 0, iter_time = 0, total_time = 0;

    double *r = MALLOC(double, A->m);
    copyVector(r, b, A->m);
    CSR *L, *U;

    total_time -= getCurrentTimeMilli();

    ic_time -= getCurrentTimeMilli();
    IC0_preconditioner(A, L, U, PCG_REF, nullptr);
    ic_time += getCurrentTimeMilli();

    pre_time -= getCurrentTimeMilli();
    // preprocessing for trsv and spmv
    sparse_matrix_t matrixL, matrixU, matrixA;
    struct matrix_descr descL, descU, descA;
    sparse_status_t retL = mkl_sparse_d_create_csr(&matrixL, SPARSE_INDEX_BASE_ZERO, L->m, L->n,
                                                   L->p, L->p + 1, L->i, L->x);
    sparse_status_t retU = mkl_sparse_d_create_csr(&matrixU, SPARSE_INDEX_BASE_ZERO, U->m, U->n,
                                                   U->p, U->p + 1, U->i, U->x);
    sparse_status_t retA = mkl_sparse_d_create_csr(&matrixA, SPARSE_INDEX_BASE_ZERO, A->m, A->n,
                                                   A->p, A->p + 1, A->i, A->x);
    descL.diag = SPARSE_DIAG_NON_UNIT;
    descL.mode = SPARSE_FILL_MODE_LOWER; // 下三角
    descL.type = SPARSE_MATRIX_TYPE_TRIANGULAR;
    descU.diag = SPARSE_DIAG_NON_UNIT;
    descU.mode = SPARSE_FILL_MODE_UPPER; // 上三角
    descU.type = SPARSE_MATRIX_TYPE_TRIANGULAR;
    descA.diag = SPARSE_DIAG_NON_UNIT;
    descA.mode = SPARSE_FILL_MODE_FULL; // FULL
    descA.type = SPARSE_MATRIX_TYPE_GENERAL;

    retL = mkl_sparse_set_sv_hint(matrixL, SPARSE_OPERATION_NON_TRANSPOSE, descL, 200);
    retU = mkl_sparse_set_sv_hint(matrixU, SPARSE_OPERATION_NON_TRANSPOSE, descU, 200);
    retL = mkl_sparse_set_memory_hint(matrixL, SPARSE_MEMORY_AGGRESSIVE);
    retU = mkl_sparse_set_memory_hint(matrixU, SPARSE_MEMORY_AGGRESSIVE);
    retL = mkl_sparse_optimize(matrixL);
    retU = mkl_sparse_optimize(matrixU);

    retA = mkl_sparse_set_mv_hint(matrixA, SPARSE_OPERATION_NON_TRANSPOSE, descA, 200);
    retA = mkl_sparse_set_memory_hint(matrixA, SPARSE_MEMORY_AGGRESSIVE);
    retA = mkl_sparse_optimize(matrixA);
    pre_time += getCurrentTimeMilli();

    // r: r - A * x
    spmv_time -= getCurrentTimeMilli();
    // dcsrmv(A->m, A->values, A->rowptr, A->colidx, x, r, -1, 1);
    mkl_sparse_d_mv(SPARSE_OPERATION_NON_TRANSPOSE, -1.0, matrixA, descA, x, 1.0, r); // r = -Ax + r
    spmv_time += getCurrentTimeMilli();

    // double norm0 = norm(r, A->m);
    double norm0 = cblas_dnrm2(A->m, r, 1); // norm2
    double rel_err = 1.0;

    double *z = MALLOC(double, A->m);
    double *y = MALLOC(double, A->m);

    // z = M\r, where M is preconditioner
    trsv_time -= getCurrentTimeMilli();

    // lower_csr_trsv_serial(*L, y, r);
    // upper_csr_trsv_serial(*U, z, y);
    retL = mkl_sparse_d_trsv(SPARSE_OPERATION_NON_TRANSPOSE, 1.0, matrixL, descL, r, y); // Ly = r
    retU = mkl_sparse_d_trsv(SPARSE_OPERATION_NON_TRANSPOSE, 1.0, matrixU, descU, y, z); // Uz = y
    trsv_time += getCurrentTimeMilli();

    double *p = MALLOC(double, A->m);
    copyVector(p, z, A->m); // 搜索方向
    // double rz = dot(r, z, A->m);
    double rz = cblas_ddot(A->m, r, 1, z, 1);
    int k = 1;

    double *Ap = MALLOC(double, A->m);
    int stop_iteration = k;

    // iterate
    iter_time -= getCurrentTimeMilli();
    while (k <= maxiter)
    {
        double old_rz = rz;
        // step 1: spmv
        spmv_time -= getCurrentTimeMilli();
        // spmv_omp(*A, p, Ap); // Ap = A * p
        mkl_sparse_d_mv(SPARSE_OPERATION_NON_TRANSPOSE, 1.0, matrixA, descA, p, 0.0, Ap); // Ap = 1.0 * A*p + 0 * Ap
        spmv_time += getCurrentTimeMilli();

        // step 2: 计算步长 alpha
        // double alpha = old_rz / dot(p, Ap, A->m); // 更新步长
        double alpha = old_rz / cblas_ddot(A->m, p, 1, Ap, 1); // 更新步长

        // step 3: 更新解
        // waxpby(A->m, x, 1, x, alpha, p); // x = x + alpha * p
        cblas_daxpby(A->m, alpha, p, 1, 1.0, x, 1);

        // step 4: 更新残差
        // waxpby(A->m, r, 1, r, -alpha, Ap); // r = r - alpha * Ap
        cblas_daxpby(A->m, -alpha, Ap, 1, 1.0, r, 1);
        // rel_err = norm(r, A->m) / norm0;
        rel_err = cblas_dnrm2(A->m, r, 1) / norm0;
        if (rel_err < tol)
        // break;
        {
            stop_iteration = k;
        }

        // step 5: 更新预条件残差
        trsv_time -= getCurrentTimeMilli();
        // lower_csr_trsv_serial(*L, y, r);
        // upper_csr_trsv_serial(*U, z, y);
        retL = mkl_sparse_d_trsv(SPARSE_OPERATION_NON_TRANSPOSE, 1.0, matrixL, descL, r, y); // Ly = r
        retU = mkl_sparse_d_trsv(SPARSE_OPERATION_NON_TRANSPOSE, 1.0, matrixU, descU, y, z); // Uz = y
        trsv_time += getCurrentTimeMilli();

        // step 6: 更新搜索方向系数
        // rz = dot(r, z, A->m);
        rz = cblas_ddot(A->m, r, 1, z, 1);
        double beta = rz / old_rz; // 确保新的搜索方向和之间的搜索方向关于A共轭

        // step 7: 更新搜索方向
        // waxpby(A->m, p, 1, z, beta, p); // p = z + beta * p
        cblas_daxpby(A->m, 1.0, z, 1, beta, p, 1);
        ++k;
    }
    iter_time += getCurrentTimeMilli();

    total_time += getCurrentTimeMilli();

    printf("iter = %d rel_err = %g\n", k, rel_err);

    double spmv_bytes = (k + 1) * (12. * A->nnz + (4. + 2 * 8) * A->m);
    double trsv_bytes = k * (12. * L->nnz + 12. * U->nnz + (8. + 2 * 4 + 2 * 2 * 8) * L->m);
    // printf("spmv_perf = %g gbps trsv_perf = %g gbps\n", spmv_bytes / spmv_time / 1e9, trsv_bytes / trsv_time / 1e9);
    // delete LU;

    // testMap["iterations"] = k;
    testMap["iterations"] = maxiter;
    testMap["pre_time"] = pre_time;
    testMap["ic_time"] = ic_time;
    testMap["trsv_time"] = trsv_time;
    testMap["spmv_time"] = spmv_time;
    testMap["iter_time"] = iter_time;
    testMap["total_time"] = total_time;

    delete L;
    delete U;

    FREE(r);
    FREE(z);
    FREE(y);
    FREE(p);
    FREE(Ap);
    mkl_sparse_destroy(matrixL);
    mkl_sparse_destroy(matrixU);
    mkl_sparse_destroy(matrixA);
    printf("------------the MKL PCG  end !-----------------\n");
}

void pcg_ref(const CSR *A, const double *b, double *x, const int maxiter, const double tol, std::map<std::string, double> &testMap)
{
  printf("------------the OMP PCG !-----------------\n");

  double pre_time = 0, ic_time = 0, trsv_time = 0, spmv_time = 0, iter_time = 0, total_time = 0;

  total_time -= getCurrentTimeMilli();

  double *r = MALLOC(double, A->m);
  copyVector(r, b, A->m);
  CSR *L, *U;

  ic_time -= getCurrentTimeMilli();
  IC0_preconditioner(A, L, U, PCG_REF, nullptr);
  ic_time += getCurrentTimeMilli();

  // r: r - A * x
  spmv_time -= getCurrentTimeMilli();
  dcsrmv(A->m, A->x, A->p, A->i, x, r, -1, 1);
  spmv_time += getCurrentTimeMilli();

  double norm0 = norm(r, A->m);
  double rel_err = 1.0;

  double *z = MALLOC(double, A->m);
  double *y = MALLOC(double, A->m);

  // z = M\r, where M is preconditioner
  trsv_time -= getCurrentTimeMilli();
  lower_csr_trsv_serial(*L, y, r);
  upper_csr_trsv_serial(*U, z, y);
  trsv_time += getCurrentTimeMilli();

  double *p = MALLOC(double, A->m);
  copyVector(p, z, A->m); // 搜索方向
  double rz = dot(r, z, A->m);
  int k = 1;

  double *Ap = MALLOC(double, A->m);
  int stop_iteration = k;

  // iterate
  iter_time -= getCurrentTimeMilli();
  while (k <= maxiter)
  {
    double old_rz = rz;
    // step 1: spmv
    spmv_time -= getCurrentTimeMilli();
    spmv_omp(*A, p, Ap); // Ap = A * p
    spmv_time += getCurrentTimeMilli();

    // step 2: 计算步长 alpha
    double alpha = old_rz / dot(p, Ap, A->m); // 更新步长

    // step 3: 更新解
    waxpby(A->m, x, 1, x, alpha, p);

    // step 4: 更新残差
    waxpby(A->m, r, 1, r, -alpha, Ap); // r = r - alpha * A * Ap
    rel_err = norm(r, A->m) / norm0;
    if (rel_err < tol)
    {
      stop_iteration = k;
    }

    // step 5: 更新预条件残差
    trsv_time -= getCurrentTimeMilli();
    lower_csr_trsv_serial(*L, y, r);
    upper_csr_trsv_serial(*U, z, y);
    trsv_time += getCurrentTimeMilli();

    // step 6: 更新搜索方向系数
    rz = dot(r, z, A->m);
    double beta = rz / old_rz; // 确保新的搜索方向和之间的搜索方向关于A共轭

    // step 7: 更新搜索方向
    waxpby(A->m, p, 1, z, beta, p); // p = z + beta * p
    ++k;
  }
  iter_time += getCurrentTimeMilli();

  total_time += getCurrentTimeMilli();

  printf("iter = %d rel_err = %g\n", k, rel_err);

  double spmv_bytes = (k + 1) * (12. * A->nnz + (4. + 2 * 8) * A->m);
  double trsv_bytes = k * (12. * L->nnz + 12. * U->nnz + (8. + 2 * 4 + 2 * 2 * 8) * L->m);
  // printf("spmv_perf = %g gbps trsv_perf = %g gbps\n", spmv_bytes / spmv_time / 1e9, trsv_bytes / trsv_time / 1e9);
  // delete LU;

  // testMap["iterations"] = k;
  testMap["iterations"] = maxiter;
  testMap["pre_time"] = pre_time;
  testMap["ic_time"] = ic_time;
  testMap["trsv_time"] = trsv_time;
  testMap["spmv_time"] = spmv_time;
  testMap["iter_time"] = iter_time;
  testMap["total_time"] = total_time;

  delete L;
  delete U;

  FREE(r);
  FREE(z);
  FREE(y);
  FREE(p);
  FREE(Ap);
  printf("------------the OMP PCG  end !-----------------\n");
}

void IC0_preconditioner(const CSR *A, CSR *&L, CSR *&U, PCG_TYPE type, SchedulerHDagg *scheduler)
{
  // A->make0BasedIndexing();
  int m = A->m;
  int n = A->n;
  int nnz = A->nnz;
  int nnzL, nnzU;
  // SPD matrix
  nnzL = nnzU = (nnz + m) / 2;

  int *diagptr = new int[m];

  // ensure that the diagonal element is existed
  for (int i = 0; i < n; i++)
  {
    diagptr[i] = A->p[i + 1] - 1; // 默认是该行的最后一个元素
    for (int j = A->p[i]; j < A->p[i + 1]; j++)
    {
      if (A->i[j] >= i)
      {
        diagptr[i] = j;
        break;
      }
    }
  }
  // 创建 L和U的结构
  L = new CSR(m, n, nnzL);
  U = new CSR(m, n, nnzU);
#pragma omp parallel for
  for (int i = 0; i < m; i++)
  {
    L->p[i + 1] = diagptr[i] - A->p[i] + 1; // contain diagonal elements
    U->p[i + 1] = A->p[i + 1] - diagptr[i];
  }

  for (int i = 0; i < m; i++)
  {
    L->p[i + 1] += L->p[i];
    U->p[i + 1] += U->p[i];
  }

#pragma omp parallel for
  for (int i = 0; i < m; i++)
  {
    std::copy(A->i + A->p[i], A->i + diagptr[i] + 1, L->i + L->p[i]);
    std::copy(A->i + diagptr[i], A->i + A->p[i + 1], U->i + U->p[i]);
  }

  // 进行分解程序
  double *lu = MALLOC(double, nnz);
  std::copy(A->x, A->x + nnz, lu);
#ifndef NDEBUG
  for (int i = 0; i < nnz; i++)
  {
    assert(std::isnan(lu[i]) == false);
    assert(std::isinf(lu[i]) == false);
  }
#endif

  switch (type)
  {
  case PCG_REF:
    // printf("run IC0 Serial!\n");
    spic0_csr_uL_serial(A, lu, diagptr);
    // printf("run IC0 Serial!\n");
    fflush(stdout);
    break;
  case PCG_HDagg:
    scheduler->runIC0(A, lu, diagptr);
    break;
  case PCG_OMP:
    spic0_csr_uL_levelset(A, lu, diagptr);
    break;

  default:
    break;
  }

  // spic0_csr_uL_levelset(A, lu);

  // 填充LU
  int *U_rowptr_alias = MALLOC(int, m + 1);
  std::copy(U->p, U->p + n + 1, U_rowptr_alias);

  for (int i = 0; i < m; i++)
  {
    assert(lu[diagptr[i]] > 0);
    for (int j = A->p[i]; j <= diagptr[i]; j++)
    {
      double val = lu[j];

      int L_offset = L->p[i] + j - A->p[i];
      int U_offset = U_rowptr_alias[A->i[j]];
      L->x[L_offset] = val;
      U->x[U_offset] = val;
      U_rowptr_alias[A->i[j]]++;
    }
  }

#ifndef NDEBUG
  // CSR *UT = U->transpose();
  // bool isEqual = UT->equals(*L, true);

  // printf("%s\n", isEqual ? "the transposed U matrix is equal to L matrix!" : "the transposed U matrix is not equal to L matrix!");
  // fflush(stdout);
  // assert(isEqual);

  // delete UT;
#endif

  FREE(lu);
  FREE(U_rowptr_alias);
  delete diagptr;
}
