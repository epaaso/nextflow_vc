import os
import glob

results_dir = '/datos/home/epaaso/ancestry/nextflow_variant_calling/results'
subdirs = ['align', 'merged']

broken_links = []
total_links = 0

print(f"Checking for broken symlinks in {results_dir}...")

for subdir in subdirs:
    path = os.path.join(results_dir, subdir)
    if not os.path.exists(path):
        print(f"Warning: Directory {path} does not exist.")
        continue
        
    for file_path in glob.glob(os.path.join(path, '*')):
        if os.path.islink(file_path):
            total_links += 1
            target = os.readlink(file_path)
            # Resolve relative symlinks
            if not os.path.isabs(target):
                target = os.path.join(os.path.dirname(file_path), target)
            
            if not os.path.exists(target):
                broken_links.append(file_path)

print(f"Total symlinks checked: {total_links}")
print(f"Broken symlinks found: {len(broken_links)}")

if broken_links:
    print("\nBroken symlinks:")
    for link in broken_links[:10]: # Print first 10
        print(link)
    if len(broken_links) > 10:
        print(f"... and {len(broken_links) - 10} more.")
else:
    print("\nNo broken symlinks found in checked directories.")
