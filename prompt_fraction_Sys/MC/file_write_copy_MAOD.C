#include "TString.h"
#include "TROOT.h"
#include "TObject.h"
#include "TFile.h"
#include "TSystem.h"
#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <cstdlib>

void file_write_copy_MAOD(bool isTestRun = true, 
                         std::string inputfile = "", 
                         std::string outfile = "", 
                         std::string jobflavour = "workday", 
                         int nCpus = 4, 
                         std::string save_outrootfile_folder = "", 
                         std::string diff_folder = "test")
{
  // Store the base working directory
  std::string base_work_dir = "/afs/cern.ch/user/d/dyadav/LcAna_2023/prompt_fraction_Sys/MC";
  
  // Change to working directory first
  gSystem->ChangeDirectory(base_work_dir.c_str());
  
  //-------------------------------------Diwakar add ----------------------------------------
  
  // SECURITY NOTE: Consider using a more secure method for handling passwords
  int proxy_result = gSystem->Exec("printf 'Diwa83037\\n' | voms-proxy-init -rfc -voms cms --out voms_proxy.txt --hours 200");
  if (proxy_result != 0) {
    std::cout << "WARNING: VOMS proxy initialization may have failed!" << std::endl;
  }
  //-----------------------------------------------------------------------------------------------------------
  

  std::cout << std::endl;

  // Validate input parameters
  if (inputfile.empty()) {
    std::cout << "ERROR: Input file path is empty!" << std::endl;
    exit(1);
  }
  
  if (outfile.empty()) {
    std::cout << "ERROR: Output file name is empty!" << std::endl;
    exit(1);
  }

  int nlines = 0;
  std::ifstream fpr(inputfile.c_str(), std::ios::in);
  std::string line;
  std::vector<std::string> file_name_vector;

  if (fpr.is_open()) {
    while (fpr.peek() != EOF) {
      getline(fpr, line);
      // Skip empty lines and whitespace-only lines
      if (line.empty() || line.find_first_not_of(" \t\n\r\f\v") == std::string::npos) continue;

      nlines++;

      if (isTestRun && nlines >= 7024) {
        std::cout << "Only " << nlines-1 << " root files are stored for test run" << std::endl;
        break;
      }

      file_name_vector.push_back(line);
    }
    fpr.close();
  } else {
    std::cout << "ERROR: Cannot open input file: " << inputfile << std::endl;
    exit(1);
  }

  std::cout << "Total file size is: " << file_name_vector.size() << std::endl;

  if (file_name_vector.empty()) {
    std::cout << "ERROR: No files found in input file!" << std::endl;
    exit(1);
  }

  int njobs = 0;

  if (isTestRun) {
    std::cout << "~~~~~~~~~~~~: Enter the njobs for test run: ~~~~~~~~~~~~~~~~~" << std::endl;
  } else {
    std::cout << "~~~~~~~~~~~~: Enter the njobs for final run: ~~~~~~~~~~~~~~~~~" << std::endl;
  }
  
  std::cout << "Enter the number of jobs you want: " << std::endl;
  std::cin >> njobs;

  // Validate njobs input
  if (std::cin.fail() || njobs <= 0) {
    std::cout << "ERROR: Number of jobs must be a positive integer!" << std::endl;
    exit(1);
  }

  int ratio = file_name_vector.size() / njobs;

  if (ratio < 1) {
    std::cout << "ERROR: Number of jobs (" << njobs << ") greater than number of files (" << file_name_vector.size() << ")" << std::endl;
    std::cout << "Number of jobs should be less than or equal to number of files, please reduce the number of jobs" << std::endl;
    exit(1);
  }

  // Job flavour (espresso=20min, microcentury=1h, longlunch=2h, workday=8h, tomorrow=1d, testmatch=3d, nextweek=1w)                                                                                                                                                                                                                                   

  int numJobs = njobs;

  // Create directory paths - using relative paths from base_work_dir
  std::string base_dir, txt_dir, condor_dir, compiler_dir, exec_dir, submission_dir;

  if (isTestRun) {
    base_dir = "Test_Divided_txt_files";
    txt_dir = Form("%s/Test_Divided_txt_files/%s/%s", base_work_dir.c_str(), outfile.c_str(), diff_folder.c_str());
  } else {
    base_dir = "Divided_txt_files";
    txt_dir = Form("%s/Divided_txt_files/%s/%s", base_work_dir.c_str(), outfile.c_str(), diff_folder.c_str());
  }

  condor_dir = Form("%s/condor_out/%s/%s", base_work_dir.c_str(), outfile.c_str(), diff_folder.c_str());
  compiler_dir = Form("%s/Compiler_Files/%s/%s", base_work_dir.c_str(), outfile.c_str(), diff_folder.c_str());
  exec_dir = Form("%s/Executable_Files/%s/%s", base_work_dir.c_str(), outfile.c_str(), diff_folder.c_str());
  submission_dir = Form("%s/Submission_Files/%s/%s", base_work_dir.c_str(), outfile.c_str(), diff_folder.c_str());

  // Create directories with error checking
  std::vector<std::string> dirs_to_create = {
    Form("Test_Divided_txt_files/%s/%s", outfile.c_str(), diff_folder.c_str()),
    Form("Divided_txt_files/%s/%s", outfile.c_str(), diff_folder.c_str()),
    Form("condor_out/%s/%s", outfile.c_str(), diff_folder.c_str()),
    Form("Compiler_Files/%s/%s", outfile.c_str(), diff_folder.c_str()),
    Form("Executable_Files/%s/%s", outfile.c_str(), diff_folder.c_str()),
    Form("Submission_Files/%s/%s", outfile.c_str(), diff_folder.c_str())
  };
  
  for (const auto& dir : dirs_to_create) {
    int result = gSystem->Exec(Form("mkdir -p %s", dir.c_str()));
    if (result != 0) {
      std::cout << "WARNING: Failed to create directory: " << dir << std::endl;
    }
    
    // Only clean directories that are not compiler_dir (to avoid deleting the executable we'll create)
    if (dir.find("Compiler_Files") == std::string::npos) {
      gSystem->Exec(Form("rm -rf %s/*", dir.c_str()));
    }
  }

  // Create output root file directory
  gSystem->Exec(Form("mkdir -p %s/%s/%s", save_outrootfile_folder.c_str(), outfile.c_str(), diff_folder.c_str()));

  // Create divided files
  for (int i = 0; i < njobs; i++) {
    int start = i * ratio;
    int end = (i == njobs - 1) ? file_name_vector.size() : (i + 1) * ratio;

    std::string output_filename;
    if (isTestRun) {
      output_filename = Form("Test_Divided_txt_files/%s/%s/Outfile_%s_%d.txt", 
                            outfile.c_str(), diff_folder.c_str(), outfile.c_str(), i);
    } else {
      output_filename = Form("Divided_txt_files/%s/%s/Outfile_%s_%d.txt", 
                            outfile.c_str(), diff_folder.c_str(), outfile.c_str(), i);
    }
    
    std::ofstream fout(output_filename.c_str());
    
    if (!fout.is_open()) {
      std::cout << "ERROR: Cannot open output file for job " << i << ": " << output_filename << std::endl;
      continue;
    }

    for (int k = start; k < end; k++) {
      fout << file_name_vector[k] << std::endl;
    }
    fout.close();
  }

  // Compile the analysis code - check if getEfficiency.C exists
  if (gSystem->AccessPathName("MC_DCA_significance.C")) {
    std::cout << "ERROR: MC_DCA_significance.C not found in current directory: " << base_work_dir << std::endl;
    exit(1);
  }
  /*
  std::string compile_command = Form("g++ -o %s/compile_%s_%s.out MC_DCA_syst.C `root-config --cflags --glibs` -lTMVA -Wno-deprecated-declarations",
                                    Form("Compiler_Files/%s/%s", outfile.c_str(), diff_folder.c_str()),
                                    outfile.c_str(), diff_folder.c_str());
  */

  std::string compile_command = Form("g++ -o %s/compile_%s_%s.out MC_DCA_significance.C `root-config --cflags --glibs` -lTMVA -Wno-deprecated-declarations",
                                    Form("Compiler_Files/%s/%s", outfile.c_str(), diff_folder.c_str()),
                                    outfile.c_str(), diff_folder.c_str());
  
  std::cout << "Compiling with command: " << compile_command << std::endl;
  
  int compile_result = gSystem->Exec(compile_command.c_str());

  if (compile_result != 0) {
    std::cout << "ERROR: Compilation failed!" << std::endl;
    std::cout << "Compilation command: " << compile_command << std::endl;
    exit(1);
  }

  // Create executable script
  std::string exec_script_path = Form("Executable_Files/%s/%s/submit_%s_%s.sh", 
                                     outfile.c_str(), diff_folder.c_str(), outfile.c_str(), diff_folder.c_str());
  
  std::ofstream myfile_exe(exec_script_path.c_str());
  
  if (!myfile_exe.is_open()) {
    std::cout << "ERROR: Cannot create executable script file: " << exec_script_path << std::endl;
    exit(1);
  }

  myfile_exe << "#!/bin/bash" << std::endl;
  myfile_exe << std::endl;
  myfile_exe << "cd " << base_work_dir << std::endl;
  myfile_exe << "echo \"Submit skim jobs at \"" << std::endl;
  myfile_exe << "echo \"PWD: $PWD\"" << std::endl;
  myfile_exe << "echo \"Arguments: $1 $2 $3\"" << std::endl;
  myfile_exe << "" << std::endl;

  // Use relative path for the compiled executable from base_work_dir
  myfile_exe << Form("./Compiler_Files/%s/%s/compile_%s_%s.out",
                    outfile.c_str(), diff_folder.c_str(), outfile.c_str(), diff_folder.c_str());
  myfile_exe << " \"$1\" \"$2\" \"$3\"" << std::endl;

  myfile_exe << std::endl;
  myfile_exe.close();

  gSystem->Exec(Form("chmod 755 %s", exec_script_path.c_str()));

  // Create condor submission file
  std::string submission_file_path = Form("Submission_Files/%s/%s/Submission_%s_%s.sub", 
                                         outfile.c_str(), diff_folder.c_str(), outfile.c_str(), diff_folder.c_str());
  
  std::ofstream myfile(submission_file_path.c_str());
  
  if (!myfile.is_open()) {
    std::cout << "ERROR: Cannot create submission file: " << submission_file_path << std::endl;
    exit(1);
  }

  myfile << "universe     = vanilla" << std::endl;
  myfile << "getenv       = True" << std::endl;
  myfile << "executable   = " << base_work_dir << "/" << exec_script_path << std::endl;
  myfile << "+JobFlavour  = \"" << jobflavour << "\"" << std::endl;
  myfile << "requirements = ( (OpSysAndVer =?= \"AlmaLinux9\") && (CERNEnvironment =?= \"qa\") )" << std::endl;
  myfile << "RequestCpus  = " << nCpus << std::endl;
  myfile << "transfer_input_files  = " << base_work_dir << "/voms_proxy.txt" << std::endl;
  myfile << "environment = \"X509_USER_PROXY=voms_proxy.txt\"" << std::endl;
  myfile << std::endl;

  myfile << "log          = " << base_work_dir << Form("/condor_out/%s/%s/%s_%s_$(process).log",
                                                      outfile.c_str(), diff_folder.c_str(), outfile.c_str(), diff_folder.c_str()) << std::endl;
  myfile << "output       = " << base_work_dir << Form("/condor_out/%s/%s/%s_%s_$(process).out",
                                                      outfile.c_str(), diff_folder.c_str(), outfile.c_str(), diff_folder.c_str()) << std::endl;
  myfile << "error        = " << base_work_dir << Form("/condor_out/%s/%s/%s_%s_$(process).err",
                                                      outfile.c_str(), diff_folder.c_str(), outfile.c_str(), diff_folder.c_str()) << std::endl;

  if (isTestRun) {
    myfile << "arguments    = " << base_work_dir << Form("/Test_Divided_txt_files/%s/%s/Outfile_%s_$(process).txt",
                                                        outfile.c_str(), diff_folder.c_str(), outfile.c_str());
  } else {
    myfile << "arguments    = " << base_work_dir << Form("/Divided_txt_files/%s/%s/Outfile_%s_$(process).txt",
                                                        outfile.c_str(), diff_folder.c_str(), outfile.c_str());
  }
  myfile << " $(process) " << Form("%s/%s/%s", save_outrootfile_folder.c_str(), outfile.c_str(), diff_folder.c_str()) << std::endl;

  myfile << "queue " << numJobs << std::endl;
  myfile << std::endl;
  myfile.close();

  std::cout << "Job submission setup completed successfully!" << std::endl;
  std::cout << "Submission file: " << submission_file_path << std::endl;
  std::cout << "To submit jobs, run: condor_submit " << submission_file_path << std::endl;
  std::cout << "Working directory: " << base_work_dir << std::endl;
}
