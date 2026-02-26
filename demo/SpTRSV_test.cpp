
#include <csv_utils.h>
#include <iostream>
// #include <metis_interface.h>
#include <omp.h>
#include <sparse_io.h>
#include <test_utils.h>
#include "SPM.hpp"
#include "SpTRSV_runtime.h"

using namespace sym_lib;

int main(int argc, char *argv[])
{

  if (argc < 4)
  {
    cout << "program parameter is insufficient\n"
         << endl;
    exit(2);
  }

  char *matrix_file = argv[1];
  int nthreads = atoi(argv[2]);
  char *timeStamp = argv[3];

  int num_test = atoi(argv[4]);

  omp_set_num_threads(nthreads);

  int base = 0;
  bool isLower = true;
  int *perm;
  cout << "matrix: " << matrix_file << endl;
  SPM::CSR *csrA = new SPM::CSR((char *)matrix_file, isLower, base);

  int m = csrA->m;
  int n = csrA->n;
  int nnz = csrA->getNnz();
  assert(m == n); // sptrsv matrix must is a square matrix

  // csrA->print();

  SPM::CSC *cscA = new SPM::CSC(m, n, nnz);
  SPM::CSR::transpositionToCSC(csrA, cscA);
  // initialize CSC and CSR lower matrix
  CSC *Lower_A_CSC, *A = nullptr;
  CSR *Lower_A_CSR;
  Lower_A_CSC = new CSC(m, n, nnz);
  copyVector(Lower_A_CSC->i, cscA->rowidx, nnz);
  copyVector(Lower_A_CSC->p, cscA->colptr, n + 1);
  copyVector(Lower_A_CSC->x, cscA->values, nnz);
  Lower_A_CSC->stype = 1;
  Lower_A_CSC->is_pattern = false;

  Lower_A_CSR = new CSR(m, n, nnz);
  copyVector(Lower_A_CSR->i, csrA->colidx, nnz);
  copyVector(Lower_A_CSR->p, csrA->rowptr, m + 1);
  copyVector(Lower_A_CSR->x, csrA->values, nnz);
  Lower_A_CSR->stype = 1;
  Lower_A_CSR->is_pattern = false;

  printf("%s\n", csrA->hasZeroDiag() ? "exist zero diag" : "not exist zero diag");

  delete csrA;
  delete cscA;

  std::string matrix_name = string(matrix_file);
  /// Re-ordering matrix A
  //    std::cout << "METIS IS NOT ACTIVATED" << std::endl;
  // #ifdef METIS
  //   std::cout << "METIS IS ACTIVATED" << std::endl;
  //   // We only reorder A since dependency matters more in l-solve.
  //   A = make_full(Lower_A_CSC);
  //   delete Lower_A_CSC;
  //   metis_perm_general(A, perm);
  //   Lower_A_CSC = make_half(A->n, A->p, A->i, A->x);
  //   CSC *Lt = transpose_symmetric(Lower_A_CSC, perm);
  //   CSC *L1_ord = transpose_symmetric(Lt, NULLPNTR);
  //   delete Lower_A_CSC;
  //   Lower_A_CSC = L1_ord;
  //   Lower_A_CSR = csc_to_csr(Lower_A_CSC);
  //   delete Lt;
  //   delete A;
  //   delete[] perm;
  // #else
  //   CSC *tmp =
  //       make_half(Lower_A_CSC->n, Lower_A_CSC->p, Lower_A_CSC->i, Lower_A_CSC->x);
  //   delete Lower_A_CSC;
  //   Lower_A_CSC = tmp;
  //   Lower_A_CSR = csc_to_csr(Lower_A_CSC);
  // #endif

  nnz = Lower_A_CSC->nnz;

  bool isLfactor = false;

  double *y_serial, *y_correct = new double[n],
                    *y_blocked_correct = new double[n];
  double *y_serial_perfect, *y_correct_perfect = new double[n];
  std::cout << "Starting SpTrSv Runtime analysis" << std::endl;

  std::vector<std::string> Runtime_headers;
  Runtime_headers.emplace_back("Matrix_Name");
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
  //   std::string Data_name = "SpTrSv_Final_20";
  std::string Data_name = "../csv/SpTrSv_HDAGG_O3_" + std::string("thread_") + std::to_string(nthreads) + std::string("_") + argv[3];
  profiling_utils::CSVManager runtime_csv(Data_name, "some address",
                                          Runtime_headers, false);
  auto tmp = make_full(Lower_A_CSC);
  auto CSR_A = csc_to_csr(tmp);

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
  Sptrsv_LL_Serial LL_serial(Lower_A_CSR, Lower_A_CSC, NULLPNTR,
                             "LL serial"); // seq
  LL_serial.set_num_test(num_test);
  auto LL_serial_runtime = LL_serial.evaluate();
  y_serial = LL_serial.solution();
  copy_vector(0, n, y_serial, y_correct);
  std::cout << "Running LL Serial Code - The runtime:"
            << LL_serial_runtime.elapsed_time << std::endl;
  runtime_csv.addElementToRecord(Mat_name, "Matrix_Name");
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

  //"********************* LL Levelset *********************"
  for (auto &core : Cores)
  {
    SpTrsv_LL_Wavefront LL_lvl_obj(Lower_A_CSR, Lower_A_CSC, y_correct,
                                   "LL Levelset ", core);
    timing_measurement LL_lvl_runtime;
    omp_set_num_threads(core);
    LL_lvl_obj.set_num_test(num_test);
    LL_lvl_runtime = LL_lvl_obj.evaluate();
    std::cout << "Running LL Levelset Code with #core: " << core
              << " - The runtime:" << LL_lvl_runtime.elapsed_time << std::endl;
    int part_no, nlevels;
    LL_lvl_obj.getWaveStatistic(nlevels, part_no);
    runtime_csv.addElementToRecord(Mat_name, "Matrix_Name");
    runtime_csv.addElementToRecord(num_test, "test_turns");
    runtime_csv.addElementToRecord("Wavefront", "Algorithm");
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
// #ifdef SPMP
//   //"********************* LL Levelset *********************"
//   for (auto &core : Cores)
//   {
//     SpTrsv_LL_Parallel_Wavefront LL_lvl_obj(CSR_A, Lower_A_CSR, Lower_A_CSC,
//                                             y_correct, "LL Levelset ", core);
//     timing_measurement LL_lvl_runtime;
//     omp_set_num_threads(core);
//     LL_lvl_obj.set_num_test(num_test);
//     LL_lvl_runtime = LL_lvl_obj.evaluate();
//     std::cout << "Running LL parallel Levelset Code with #core: " << core
//               << " - The runtime:" << LL_lvl_runtime.elapsed_time << std::endl;
//     int part_no, nlevels;
//     LL_lvl_obj.getWaveStatistic(nlevels, part_no);
//     runtime_csv.addElementToRecord(Mat_name, "Matrix_Name");
//     runtime_csv.addElementToRecord(num_test, "test_turns");
//     runtime_csv.addElementToRecord("Parallel_Wavefront", "Algorithm");
//     runtime_csv.addElementToRecord("LL", "Kernel");
//     runtime_csv.addElementToRecord(core, "Core");
//     runtime_csv.addElementToRecord(LL_lvl_obj.getSchedulingTime(),
//                                    "Scheduling_Time");
//     runtime_csv.addElementToRecord(LL_lvl_runtime.elapsed_time,
//                                    "Executor_Runtime");
//     runtime_csv.addElementToRecord(nlevels, "nlevel");
//     double profitable =
//         (LL_lvl_obj.getSchedulingTime()) /
//         (LL_serial_runtime.elapsed_time - LL_lvl_runtime.elapsed_time);
//     runtime_csv.addElementToRecord(profitable, "Profitable");
//     runtime_csv.addRecord();
//   }
// #endif
  //"********************* LL Tree + Levelset *********************"
  // for (auto &core : Cores) {
  //   SpTrSv_LL_Tree_Wavefront_No_unPACK LL_lvl_obj(
  //       Lower_A_CSR, Lower_A_CSC, y_correct, "LL Tree Levelset ", core);
  //   timing_measurement LL_lvl_runtime;
  //   omp_set_num_threads(core);
  //   LL_lvl_runtime = LL_lvl_obj.evaluate();
  //   std::cout << "Running LL Levelset + Tree Code with #core: " << core
  //             << " - The runtime:" << LL_lvl_runtime.elapsed_time << std::endl;
  //   int part_no, nlevels;
  //   LL_lvl_obj.getWaveStatistic(nlevels, part_no);
  //   runtime_csv.addElementToRecord(Mat_name, "Matrix_Name");
  //   runtime_csv.addElementToRecord("Tree_Wavefront", "Algorithm");
  //   runtime_csv.addElementToRecord("LL", "Kernel");
  //   runtime_csv.addElementToRecord(core, "Core");
  //   runtime_csv.addElementToRecord(LL_lvl_obj.getSchedulingTime(),
  //                                  "Scheduling_Time");
  //   runtime_csv.addElementToRecord(LL_lvl_runtime.elapsed_time,
  //                                  "Executor_Runtime");
  //   runtime_csv.addElementToRecord(nlevels, "nlevel");
  //   double profitable =
  //       (LL_lvl_obj.getSchedulingTime()) /
  //       (LL_serial_runtime.elapsed_time - LL_lvl_runtime.elapsed_time);
  //   runtime_csv.addElementToRecord(profitable, "Profitable");
  //   runtime_csv.addRecord();
  // }
  //"********************* LL HDAGG *********************"
  // for (auto &core : Cores)
  // {
  //   for (auto &&bin : bin_pack)
  //   {
  //     SpTrSv_LL_HDAGG LL_lvl_obj(Lower_A_CSR, Lower_A_CSC, y_correct,
  //                                "LL HDAGG ", core, bin);
  //     timing_measurement LL_lvl_runtime;
  //     omp_set_num_threads(core);
  //     LL_lvl_obj.set_num_test(num_test);
  //     LL_lvl_runtime = LL_lvl_obj.evaluate();
  //     if (bin)
  //     {
  //       std::cout << "Running LL HDAGG with BIN Code with #core: " << core
  //                 << " - The runtime:" << LL_lvl_runtime.elapsed_time
  //                 << std::endl;
  //     }
  //     else
  //     {
  //       std::cout << "Running LL HDAGG Code with #core: " << core
  //                 << " - The runtime:" << LL_lvl_runtime.elapsed_time
  //                 << std::endl;
  //     }
  //     int part_no, nlevels;
  //     LL_lvl_obj.getWaveStatistic(nlevels, part_no);
  //     double avg_par = part_no * 1.0 / nlevels;
  //     runtime_csv.addElementToRecord(Mat_name, "Matrix_Name");
  //     runtime_csv.addElementToRecord(num_test, "test_turns");
  //     if (bin)
  //     {
  //       runtime_csv.addElementToRecord("HDAGG_BIN", "Algorithm");
  //     }
  //     else
  //     {
  //       runtime_csv.addElementToRecord("HDAGG_NO_BIN", "Algorithm");
  //     }
  //     runtime_csv.addElementToRecord("LL", "Kernel");
  //     runtime_csv.addElementToRecord(core, "Core");
  //     runtime_csv.addElementToRecord(LL_lvl_obj.getSchedulingTime(),
  //                                    "Scheduling_Time");
  //     runtime_csv.addElementToRecord(LL_lvl_runtime.elapsed_time,
  //                                    "Executor_Runtime");

  //     runtime_csv.addElementToRecord(nlevels, "nlevel");
  //     double profitable =
  //         (LL_lvl_obj.getSchedulingTime()) /
  //         (LL_serial_runtime.elapsed_time - LL_lvl_runtime.elapsed_time);
  //     runtime_csv.addElementToRecord(profitable, "Profitable");

  //     runtime_csv.addRecord();
  //   }
  // }
  // //"********************* LL Tree HDAGG *********************"
  // for (auto &core : Cores)
  // {
  //   for (auto &&bin : bin_pack)
  //   {
  //     SpTrSv_LL_Tree_HDAGG LL_lvl_obj(Lower_A_CSR, Lower_A_CSC, y_correct,
  //                                     "LL Tree HDAGG ", core, isLfactor, bin);
  //     timing_measurement LL_lvl_runtime;
  //     omp_set_num_threads(core);
  //     LL_lvl_obj.set_num_test(num_test);
  //     LL_lvl_runtime = LL_lvl_obj.evaluate();
  //     if (bin)
  //     {
  //       std::cout << "Running LL Tree HDAGG with BIN Code with #core: " << core
  //                 << " - The runtime:" << LL_lvl_runtime.elapsed_time
  //                 << std::endl;
  //     }
  //     else
  //     {
  //       std::cout << "Running LL Tree HDAGG Code with #core: " << core
  //                 << " - The runtime:" << LL_lvl_runtime.elapsed_time
  //                 << std::endl;
  //     }
  //     int part_no, nlevels;
  //     LL_lvl_obj.getWaveStatistic(nlevels, part_no);
  //     runtime_csv.addElementToRecord(Mat_name, "Matrix_Name");
  //     runtime_csv.addElementToRecord(num_test, "test_turns");
  //     if (bin)
  //     {
  //       runtime_csv.addElementToRecord("Tree_HDAGG_BIN", "Algorithm");
  //     }
  //     else
  //     {
  //       runtime_csv.addElementToRecord("Tree_HDAGG_NO_BIN", "Algorithm");
  //     }
  //     runtime_csv.addElementToRecord("LL", "Kernel");
  //     runtime_csv.addElementToRecord(core, "Core");
  //     runtime_csv.addElementToRecord(LL_lvl_obj.getSchedulingTime(),
  //                                    "Scheduling_Time");
  //     runtime_csv.addElementToRecord(LL_lvl_runtime.elapsed_time,
  //                                    "Executor_Runtime");

  //     runtime_csv.addElementToRecord(nlevels, "nlevel");
  //     double profitable =
  //         (LL_lvl_obj.getSchedulingTime()) /
  //         (LL_serial_runtime.elapsed_time - LL_lvl_runtime.elapsed_time);
  //     runtime_csv.addElementToRecord(profitable, "Profitable");
  //     runtime_csv.addRecord();
  //   }
  // }
  //"********************* LL Tree BFS HDAGG *********************"
  for (auto &core : Cores)
  {
    for (auto &&bin : {true})
    {
      SpTrSv_LL_Tree_HDAGG_BFS LL_lvl_obj(Lower_A_CSR, Lower_A_CSC, y_correct,
                                          "LL Tree BFS HDAGG ", core, isLfactor,
                                          bin);
      timing_measurement LL_lvl_runtime;
      omp_set_num_threads(core);
      LL_lvl_obj.set_num_test(num_test);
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
      int part_no, nlevels;
      LL_lvl_obj.getWaveStatistic(nlevels, part_no);

      runtime_csv.addElementToRecord(Mat_name, "Matrix_Name");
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
      SpTrSv_LL_Tree_HDAGG_BFS_P2P LL_lvl_obj(
          Lower_A_CSR, Lower_A_CSC, y_correct, "LL Tree BFS HDAGG P2P ", core,
          isLfactor, bin);
      timing_measurement LL_lvl_runtime;
      LL_lvl_obj.set_num_test(num_test);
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
      int part_no, nlevels, p2pNum;
      LL_lvl_obj.getWaveStatistic(nlevels, part_no, p2pNum);

      runtime_csv.addElementToRecord(Mat_name, "Matrix_Name");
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
      runtime_csv.addElementToRecord(p2pNum, "nlevel");
      double profitable =
          (LL_lvl_obj.getSchedulingTime()) /
          (LL_serial_runtime.elapsed_time - LL_lvl_runtime.elapsed_time);
      runtime_csv.addElementToRecord(profitable, "Profitable");
      runtime_csv.addRecord();
    }
  }
#endif
  // //"********************* LL LBC *********************"
  // std::vector<int> P3 = {5000};
  // for (auto core : Cores) {
  //   for (auto p3 : P3) {
  //     SpTrSv_LL_LBC LL_lvl_obj(Lower_A_CSR, Lower_A_CSC, y_correct,
  //                              "LL LBC_Tree", core);
  //     omp_set_num_threads(core);
  //     LL_lvl_obj.setP2_P3(-1, p3);
  //     auto LL_lvl_runtime = LL_lvl_obj.evaluate();
  //     std::cout << "Running LL LBC_Tree Code with #core: " << core
  //               << " and P3=" << p3
  //               << " - The runtime:" << LL_lvl_runtime.elapsed_time
  //               << std::endl;
  //     int part_no, nlevels;
  //     LL_lvl_obj.getWaveStatistic(nlevels, part_no);

  //     runtime_csv.addElementToRecord(Mat_name, "Matrix_Name");
  //     runtime_csv.addElementToRecord("LBC", "Algorithm");
  //     runtime_csv.addElementToRecord("LL", "Kernel");
  //     runtime_csv.addElementToRecord(core, "Core");
  //     runtime_csv.addElementToRecord(LL_lvl_obj.getSchedulingTime(),
  //                                    "Scheduling_Time");
  //     runtime_csv.addElementToRecord(LL_lvl_runtime.elapsed_time,
  //                                    "Executor_Runtime");
  //     runtime_csv.addElementToRecord(nlevels, "nlevel");
  //     double profitable =
  //         (LL_lvl_obj.getSchedulingTime()) /
  //         (LL_serial_runtime.elapsed_time - LL_lvl_runtime.elapsed_time);
  //     runtime_csv.addElementToRecord(profitable, "Profitable");
  //     runtime_csv.addRecord();
  //   }
  // }
  // //"********************* MKL *********************"
  // for (auto &core : Cores) {
  //   omp_set_num_threads(core);
  //   SpTrSv_LL_MKL LL_lvl_obj(Lower_A_CSR, Lower_A_CSC, y_correct, "LL MKL",
  //                            core);
  //   timing_measurement LL_lvl_runtime;
  //   LL_lvl_runtime = LL_lvl_obj.evaluate();
  //   std::cout << "Running LL MKL Code with #core: " << core
  //             << " - The runtime:" << LL_lvl_runtime.elapsed_time << std::endl;
  //   runtime_csv.addElementToRecord(Mat_name, "Matrix_Name");
  //   runtime_csv.addElementToRecord("MKL", "Algorithm");
  //   runtime_csv.addElementToRecord("LL", "Kernel");
  //   runtime_csv.addElementToRecord(core, "Core");
  //   runtime_csv.addElementToRecord(LL_lvl_obj.getSchedulingTime(),
  //                                  "Scheduling_Time");
  //   runtime_csv.addElementToRecord(LL_lvl_runtime.elapsed_time,
  //                                  "Executor_Runtime");
  //   double profitable =
  //       (LL_lvl_obj.getSchedulingTime()) /
  //       (LL_serial_runtime.elapsed_time - LL_lvl_runtime.elapsed_time);
  //   runtime_csv.addElementToRecord(profitable, "Profitable");
  //   runtime_csv.addElementToRecord(1, "nlevel");
  //   runtime_csv.addRecord();
  // }

//   #ifdef DAGP
//   //"********************* DAGP *********************"
//   for (auto &core : Cores) {
//     std::vector<int> Parts{1000};
//     for (auto &part : Parts) {
//       SpTrSv_LL_DAGP LL_lvl_obj(Lower_A_CSR, Lower_A_CSC, y_correct, "LL DAGP",
//                                 part, core);
//       omp_set_num_threads(core);
//       timing_measurement LL_lvl_runtime;
//       LL_lvl_runtime = LL_lvl_obj.evaluate();
//       std::cout << "Running LL DAGP Code with #core: " << core
//                 << " - The runtime:" << LL_lvl_runtime.elapsed_time
//                 << std::endl;
//       int part_no, nlevels;
//       LL_lvl_obj.getWaveStatistic(nlevels, part_no);

//       runtime_csv.addElementToRecord(Mat_name, "Matrix_Name");
//       runtime_csv.addElementToRecord("DAGP", "Algorithm");
//       runtime_csv.addElementToRecord("LL", "Kernel");
//       runtime_csv.addElementToRecord(core, "Core");
//       runtime_csv.addElementToRecord(LL_lvl_obj.getSchedulingTime(),
//                                      "Scheduling_Time");
//       runtime_csv.addElementToRecord(LL_lvl_runtime.elapsed_time,
//                                      "Executor_Runtime");
//       runtime_csv.addElementToRecord(nlevels, "nlevel");

//       runtime_csv.addRecord();
//     }
//   }
// #endif
#ifdef SPMP
  //"********************* SpMP *********************"
  for (auto &core : Cores)
  {
    omp_set_num_threads(core);
    SpTrsv_LL_SpMP LL_lvl_obj(CSR_A, Lower_A_CSR, Lower_A_CSC, y_correct,
                              "LL SpMP", core); // seq
    LL_lvl_obj.set_num_test(num_test);
    auto LL_lvl_runtime = LL_lvl_obj.evaluate();
    // LL_lvl_runtime = LL_lvl_obj.evaluate();
    std::cout << "Running LL SpMP Code with #core: " << core
              << " - The runtime:" << LL_lvl_runtime.elapsed_time << std::endl;
    runtime_csv.addElementToRecord(Mat_name, "Matrix_Name");
    runtime_csv.addElementToRecord(num_test, "test_turns");
    runtime_csv.addElementToRecord("SpMP", "Algorithm");
    runtime_csv.addElementToRecord("LL", "Kernel");
    runtime_csv.addElementToRecord(core, "Core");
    runtime_csv.addElementToRecord(LL_lvl_obj.getSchedulingTime(),
                                   "Scheduling_Time");
    runtime_csv.addElementToRecord(LL_lvl_runtime.elapsed_time,
                                   "Executor_Runtime");
    runtime_csv.addElementToRecord(LL_lvl_obj.getNumberOfP2P(), "nlevel");
    double profitable =
        (LL_lvl_obj.getSchedulingTime()) /
        (LL_serial_runtime.elapsed_time - LL_lvl_runtime.elapsed_time);
    runtime_csv.addElementToRecord(profitable, "Profitable");
    runtime_csv.addRecord();
  }
#endif

  delete tmp;
  delete CSR_A;
  delete[] y_correct;
  delete Lower_A_CSR;
  delete Lower_A_CSC;

  delete[] y_correct_perfect;
  return 0;
}
