import reco 

r = reco.ReCo(sample_sheet_file="./sample_sheet.csv", output_dir="./processed_Pergamon")
r.run(remove_unused_files=True, cores=4)