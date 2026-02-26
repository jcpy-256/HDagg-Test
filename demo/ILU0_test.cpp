
#include <csv_utils.h>
#include <iostream>
// #include <metis_interface.h>
#include <omp.h>
#include <sparse_io.h>
#include <test_utils.h>
#include "SPM.hpp"
#include "ILU0_runtime.hpp"

using namespace sym_lib;
SPM::CSR *forceLowerSymmmetric(const SPM::CSR *csrA)
{
  using SPM::CSR;

  const int m = csrA->m;
  const int n = csrA->n;
  const int *csrColIdx = csrA->colidx;
  const int *csrRowPtr = csrA->rowptr;
  const double *csrVal = csrA->values;
  if (m != n)
  {
    std::cerr << "the matrix is no a square matrix, and the force symmetric couldn't proceed!\n";
    exit(1);
  }
  int nnz = csrA->getNnz();

  int *csrRowCounter = MALLOC(int, m + 1);
  // std::copy(csrA->rowptr, csrA->rowptr + m + 1, csrRowCounter);
  memcpy(csrRowCounter, csrA->rowptr, (m + 1) * sizeof(int));

  for (int i = 0; i < m; i++)
  {
    csrRowCounter[i] = csrRowCounter[i + 1] - csrRowCounter[i];
  }

  double maxAbsoluteValue = __DBL_MIN__;

  for (int i = 0; i < m; i++)
  {
    for (int j = csrRowPtr[i]; j < csrRowPtr[i + 1]; j++)
    {
      if (i != csrColIdx[j])
      {
        csrRowCounter[csrColIdx[j]]++;
      }
    }
  }

  exclusive_scan(csrRowCounter, m + 1);
  // assert(csrRowCounter[m] == )

  int nnz_tmp = csrRowCounter[m]; // 0-based
  assert(nnz_tmp == 2 * nnz - m);
  int *csrRowPtr_alias = (int *)malloc((m + 1) * sizeof(int));
  CHECK_POINTER(csrRowPtr_alias);
  int *csrColIdx_alias = (int *)malloc(nnz_tmp * sizeof(int));
  CHECK_POINTER(csrColIdx_alias);
  double *csrVal_alias = (double *)malloc(nnz_tmp * sizeof(double));
  CHECK_POINTER(csrVal_alias);

  memcpy(csrRowPtr_alias, csrRowCounter, (m + 1) * sizeof(int));
  memset(csrRowCounter, 0, (m + 1) * sizeof(int));

  for (int i = 0; i < m; i++)
  {
    for (int j = csrRowPtr[i]; j < csrRowPtr[i + 1]; j++)
    {
      if (i != csrColIdx[j]) // not a diagonal element
      {
        // 原始值
        int row = i;
        int col = csrColIdx[j];
        assert(row > col);
        // val =
        int offset = csrRowPtr_alias[row] + csrRowCounter[row];
        csrColIdx_alias[offset] = col;
        csrVal_alias[offset] = csrVal[j];
        csrRowCounter[row]++;
        // 对称值

        row = csrColIdx[j];
        col = i;
        assert(col > row);
        offset = csrRowPtr_alias[row] + csrRowCounter[row];
        csrColIdx_alias[offset] = col;
        csrVal_alias[offset] = csrVal[j];
        csrRowCounter[row]++;
      }
      else // diagonal element
      {
        // assert(row == col);
        int offset = csrRowPtr_alias[i] + csrRowCounter[i];
        csrColIdx_alias[offset] = csrColIdx[j];
        csrVal_alias[offset] = csrVal[j];
        // csrVal_alias[offset] = maxAbsoluteValue;
        csrRowCounter[i]++;
      }
    }
  }

#pragma omp parallel for
  for (int i = 0; i < m; i++)
  {
    quicksort(csrColIdx_alias, csrVal_alias, csrRowPtr_alias[i], csrRowPtr_alias[i + 1] - 1);
  }

  SPM::CSR *csrTmp = new SPM::CSR();
  csrTmp->m = m;
  csrTmp->n = n;
  csrTmp->colidx = csrColIdx_alias;
  csrTmp->rowptr = csrRowPtr_alias;
  csrTmp->values = csrVal_alias;

  csrTmp->diag = MALLOC(double, m);
  csrTmp->idiag = MALLOC(double, m);
  printf("orig m:%d, n:%d, nnz:%d\n", m, n, nnz);

  fflush(stdout);
  csrTmp->constructDiagPtr();
  // csrTmp->computeInverseDiag()

  SPM::CSR *csrSym = new SPM::CSR(*csrTmp);
  delete csrTmp;

  return csrSym;
}

int main(int argc, char *argv[])
{

  if (argc < 3)
  {
    cout << "program parameter is insufficient\n"
         << endl;
    exit(2);
  }

  char *matrix_file = argv[1];
  int nthreads = atoi(argv[2]);
  char *time_stamp = argv[3];
  int num_test = atoi(argv[4]);

  omp_set_num_threads(nthreads);

  int base = 0;
  bool isLower = true;
  int *perm;
  cout << "matrix: " << matrix_file << endl;
  // SPM::CSR *csrALower = new SPM::CSR((char *)matrix_file, isLower, base);
  SPM::CSR *csrASPM = new SPM::CSR((char *)matrix_file);
  // SPM::CSR *csrASymSPM = forceLowerSymmmetric(csrALower);

  int m = csrASPM->m;
  int n = csrASPM->n;
  int nnz = csrASPM->getNnz();
  assert(m == n); // ILU0 matrix must is a square matrix
  int lowerNnz = 0;
  for (int i = 0; i < n; i++)
  {
    lowerNnz += csrASPM->diagptr[i] - csrASPM->rowptr[i] + 1;
  }
  printf("lowerNnz: %d\n", lowerNnz);
  // for(int i=0; i < m; i++)
  // {
  //   printf("A rowptr: %d\n", csrASPM->rowptr[i]);
  // }

  // csrALower->print();

  SPM::CSR *csrALowerSPM = new SPM::CSR(m, n, lowerNnz);
  csrALowerSPM->rowptr[0];
  // SPM::CSC *cscALowerSPM =
  for (int i = 0; i < m; i++)
  {
    csrALowerSPM->rowptr[i + 1] = csrALowerSPM->rowptr[i] + csrASPM->diagptr[i] - csrASPM->rowptr[i] + 1;
    std::copy(csrASPM->colidx + csrASPM->rowptr[i], csrASPM->colidx + csrASPM->diagptr[i] + 1, csrALowerSPM->colidx + csrALowerSPM->rowptr[i]);
  }
  assert(csrALowerSPM->rowptr[m] == lowerNnz);
  assert(csrASPM->colidx[lowerNnz - 1] == n - 1);

  SPM::CSC *cscALowerSPM = new SPM::CSC(m, n, lowerNnz);
  SPM::CSR::transpositionToCSC(csrALowerSPM, cscALowerSPM);

  // initialize CSC and CSR lower matrix
  // copy to hdagg CSR and CSC
  CSC *Lower_A_CSC, *A = nullptr;
  CSR *Lower_A_CSR;
  Lower_A_CSC = new CSC(m, n, lowerNnz);
  copyVector(Lower_A_CSC->i, cscALowerSPM->rowidx, lowerNnz);
  copyVector(Lower_A_CSC->p, cscALowerSPM->colptr, m + 1);
  copyVector(Lower_A_CSC->x, cscALowerSPM->values, lowerNnz);
  Lower_A_CSC->stype = 1;
  Lower_A_CSC->is_pattern = false;

  Lower_A_CSR = new CSR(m, n, lowerNnz);
  copyVector(Lower_A_CSR->i, csrALowerSPM->colidx, lowerNnz);
  copyVector(Lower_A_CSR->p, csrALowerSPM->rowptr, m + 1);
  copyVector(Lower_A_CSR->x, csrALowerSPM->values, lowerNnz);
  Lower_A_CSR->stype = 1;
  Lower_A_CSR->is_pattern = false;

  // int nnz = csrALowerSPM->getNnz();
  CSR *csrA = new CSR(m, n, nnz);
  copyVector(csrA->i, csrASPM->colidx, nnz);
  copyVector(csrA->p, csrASPM->rowptr, m + 1);
  copyVector(csrA->x, csrASPM->values, nnz);

  // delete csrASPM;

  printf("%s\n", csrALowerSPM->hasZeroDiag() ? "exist zero diag" : "not exist zero diag");
  delete cscALowerSPM;
  delete csrALowerSPM;
  delete csrASPM;

  std::string matrix_name = string(matrix_file);

  // int nnz = Lower_A_CSC->nnz;

  bool isLfactor = false;

  double *y_serial, *y_correct = new double[nnz],
                    *y_blocked_correct = new double[nnz];
  double *y_serial_perfect, *y_correct_perfect = new double[nnz];
  std::cout << "Starting ILU0 Runtime analysis" << std::endl;

  std::vector<std::string> Runtime_headers;
  Runtime_headers.emplace_back("Matrix_Name");
  Runtime_headers.emplace_back("row");
  Runtime_headers.emplace_back("nnz");
  Runtime_headers.emplace_back("test_turns");
  Runtime_headers.emplace_back("Algorithm");
  Runtime_headers.emplace_back("Kernel");
  Runtime_headers.emplace_back("Core");
  Runtime_headers.emplace_back("Scheduling_Time");
  Runtime_headers.emplace_back("Executor_Runtime");
  Runtime_headers.emplace_back("nlevel");
  Runtime_headers.emplace_back("Profitable");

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
  //   std::string Data_name = "ILU0_Final_20";
  std::string Data_name = "../csv/ILU0_HDAGG_O3_" + std::string("thread_") + std::to_string(nthreads) + std::string("_") + argv[3];
  profiling_utils::CSVManager runtime_csv(Data_name, "some address",
                                          Runtime_headers, false);

  // auto tmp = make_full(Lower_A_CSC);
  // auto CSR_A = csc_to_csr(tmp);

  std::vector<int> Cores;
  if (nthreads == -1)
  {
    Cores.emplace_back(20);
  }
  else
  {
    Cores.emplace_back(nthreads);
  }

  std::vector<bool> choice{true};
  std::vector<bool> bin_pack{true};

  //"********************* LL Serial  *********************"
  ILU0_LL_Serial LL_serial(csrA, Lower_A_CSR, Lower_A_CSC, NULLPNTR,
                           "LL serial"); // seq
  LL_serial.set_num_test(num_test);
  auto LL_serial_runtime = LL_serial.evaluate();
  y_serial = LL_serial.getLU();
  copy_vector(0, nnz, y_serial, y_correct);
  std::cout << "Running LL Serial Code - The runtime:"
            << LL_serial_runtime.elapsed_time << std::endl;
  runtime_csv.addElementToRecord(Mat_name, "Matrix_Name");
    runtime_csv.addElementToRecord(m, "row");
  runtime_csv.addElementToRecord(nnz, "nnz");
  runtime_csv.addElementToRecord(num_test, "test_turns");
  runtime_csv.addElementToRecord("Serial", "Algorithm");
  runtime_csv.addElementToRecord("LL", "Kernel");
  runtime_csv.addElementToRecord(1, "Core");
  runtime_csv.addElementToRecord(0, "Scheduling_Time");
  runtime_csv.addElementToRecord(LL_serial_runtime.elapsed_time,
                                 "Executor_Runtime");
  runtime_csv.addElementToRecord(1, "nlevel");
  runtime_csv.addElementToRecord(0, "Profitable");
  runtime_csv.addRecord();

  // "********************* LL Tree BFS HDAGG *********************"
  for (auto &core : Cores)
  {
    for (auto &&bin : {true})
    {
      ILU0_LL_Tree_HDAGG_BFS LL_lvl_obj(csrA, Lower_A_CSR, Lower_A_CSC, y_correct,
                                        "LL Tree BFS HDAGG ", core, isLfactor,
                                        bin);

      LL_lvl_obj.set_num_test(num_test);
      timing_measurement LL_lvl_runtime;
      omp_set_num_threads(core);
      LL_lvl_runtime = LL_lvl_obj.evaluate();
      if (bin)
      {
        std::cout << "Running LL Tree BFS HDAGG with BIN Code with #core: "
                  << core << " - The runtime:" << LL_lvl_runtime.elapsed_time
                  << std::endl;
      }
      else
      {
        std::cout << "Running LL Tree BFS HDAGG Code with #core: " << core
                  << " - The runtime:" << LL_lvl_runtime.elapsed_time
                  << std::endl;
      }
      int part_no = 0, nlevels = 0;
      LL_lvl_obj.getWaveStatistic(nlevels, part_no);

      runtime_csv.addElementToRecord(Mat_name, "Matrix_Name");
        runtime_csv.addElementToRecord(m, "row");
  runtime_csv.addElementToRecord(nnz, "nnz");
      runtime_csv.addElementToRecord(num_test, "test_turns");
      if (bin)
      {
        runtime_csv.addElementToRecord("Tree_HDAGG_BFS_BIN", "Algorithm");
      }
      else
      {
        runtime_csv.addElementToRecord("Tree_HDAGG_BFS_NO_BIN", "Algorithm");
      }
      runtime_csv.addElementToRecord("LL", "Kernel");
      runtime_csv.addElementToRecord(core, "Core");
      runtime_csv.addElementToRecord(LL_lvl_obj.getSchedulingTime(),
                                     "Scheduling_Time");
      runtime_csv.addElementToRecord(LL_lvl_runtime.elapsed_time,
                                     "Executor_Runtime");

      runtime_csv.addElementToRecord(nlevels, "nlevel");
      double profitable =
          (LL_lvl_obj.getSchedulingTime()) /
          (LL_serial_runtime.elapsed_time - LL_lvl_runtime.elapsed_time);
      runtime_csv.addElementToRecord(profitable, "Profitable");
      runtime_csv.addRecord();
    }
  }

#ifdef SPMP
  //"********************* LL Tree BFS HDAGG P2P *********************"
  for (auto &core : Cores)
  {
    for (auto &&bin : {false})
    {
      omp_set_num_threads(core);
      ILU0_LL_Tree_HDAGG_BFS_P2P LL_lvl_obj(csrA,
                                            Lower_A_CSR, Lower_A_CSC, y_correct, "LL Tree BFS HDAGG P2P ", core,
                                            isLfactor, bin);
      LL_lvl_obj.set_num_test(num_test);
      timing_measurement LL_lvl_runtime;
      LL_lvl_runtime = LL_lvl_obj.evaluate();
      if (bin)
      {
        std::cout << "Running LL Tree BFS HDAGG P2P with BIN Code with #core: "
                  << core << " - The runtime:" << LL_lvl_runtime.elapsed_time
                  << std::endl;
      }
      else
      {
        std::cout << "Running LL Tree BFS HDAGG P2P Code with #core: " << core
                  << " - The runtime:" << LL_lvl_runtime.elapsed_time
                  << std::endl;
      }
      int part_no, nlevels;
      LL_lvl_obj.getWaveStatistic(nlevels, part_no);

      runtime_csv.addElementToRecord(Mat_name, "Matrix_Name");
        runtime_csv.addElementToRecord(m, "row");
  runtime_csv.addElementToRecord(nnz, "nnz");
      runtime_csv.addElementToRecord(num_test, "test_turns");
      if (bin)
      {
        runtime_csv.addElementToRecord("Tree_HDAGG_BFS_P2P_BIN", "Algorithm");
      }
      else
      {
        runtime_csv.addElementToRecord("Tree_HDAGG_BFS_P2P_NO_BIN", "Algorithm");
      }
      runtime_csv.addElementToRecord("LL", "Kernel");
      runtime_csv.addElementToRecord(core, "Core");
      runtime_csv.addElementToRecord(LL_lvl_obj.getSchedulingTime(),
                                     "Scheduling_Time");
      runtime_csv.addElementToRecord(LL_lvl_runtime.elapsed_time,
                                     "Executor_Runtime");
      runtime_csv.addElementToRecord(nlevels, "nlevel");
      double profitable =
          (LL_lvl_obj.getSchedulingTime()) /
          (LL_serial_runtime.elapsed_time - LL_lvl_runtime.elapsed_time);
      runtime_csv.addElementToRecord(profitable, "Profitable");
      runtime_csv.addRecord();
    }
  }
#endif

  // delete tmp;
  // delete CSR_A;

  delete csrA;
  delete[] y_correct;
  delete Lower_A_CSR;
  delete Lower_A_CSC;

  delete[] y_correct_perfect;
  return 0;
}
