import subprocess

# Run xrdfs ls and save output
cmd = "xrdfs root://cmsxrootd.fnal.gov ls /store/group/phys_heavyions/.../0000/"
files = subprocess.check_output(cmd, shell=True, text=True).splitlines()

# Filter .root files and save
with open("fast_file_list.txt", "w") as f:
    for file in files:
        if file.endswith(".root"):
            f.write(f"root://cmsxrootd.fnal.gov/{file}\n")
