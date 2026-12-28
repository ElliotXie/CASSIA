#!/usr/bin/env python3
"""
CASSIA Package Uploader for Official PyPI

This script automates the process of:
1. Automatically incrementing the version number.
2. Building the CASSIA package with the new version.
3. Uploading the package to the official PyPI repository.

Usage:
    # Auto-increment dev version (e.g., 0.3.1.dev5 -> 0.3.1.dev6) and upload
    python upload_to_pypi.py

    # Release official stable version (e.g., 0.3.1.dev5 -> 0.3.1)
    python upload_to_pypi.py --release

    # Increment minor version and upload
    python upload_to_pypi.py --increment minor

    # Manually specify a version and upload
    python upload_to_pypi.py --version 0.3.0

    # Release official stable version from local source
    python upload_to_pypi.py --release
"""

import argparse
import os
import re
import subprocess
import sys
from pathlib import Path

# PyPI API token from environment variable
# Check .env file first
env_path = Path(__file__).parent / ".env"
if env_path.exists():
    with open(env_path, "r") as f:
        for line in f:
            if line.strip() and not line.startswith("#") and "=" in line:
                key, value = line.strip().split("=", 1)
                if key.strip() == "PYPI_TOKEN":
                    os.environ["PYPI_TOKEN"] = value.strip()

PYPI_TOKEN = os.environ.get("PYPI_TOKEN")

def run_command(command, check=True, env=None):
    """Run a command (accepts argv sequence for shell=False or string)."""
    is_list = isinstance(command, (list, tuple))
    display = " ".join(str(x) for x in command) if is_list else command
    print(f"Running: {display}")
    try:
        subprocess.run(command, shell=not is_list, check=check, env=env)
    except subprocess.CalledProcessError as e:
        print(f"Error running command: {display}\n{e}", file=sys.stderr)
        sys.exit(1)

def get_current_version():
    """Get the current version from setup.py."""
    setup_path = "setup.py"
    if not os.path.exists(setup_path):
        return None
    
    with open(setup_path, 'r', encoding='utf-8') as f:
        content = f.read()
    
    match = re.search(r'version=[\'"]([^\'"]+)[\'"]', content)
    if match:
        return match.group(1)
    return None

def increment_version(version, increment_type='patch', release=False):
    """Increment version number based on semantic versioning, with support for .devN suffixes.

    Args:
        version: Current version string (e.g., "0.3.1.dev5")
        increment_type: 'major', 'minor', or 'patch'
        release: If True, strip .devN suffix and release as stable version
    """

    base_version = version
    dev_part = None

    # Handle .dev suffixes
    if '.dev' in version:
        parts = version.split('.dev')
        base_version = parts[0]
        dev_part = int(parts[1]) if len(parts) > 1 and parts[1].isdigit() else 0

    try:
        major, minor, patch = map(int, base_version.split('.'))

        # If releasing, increment patch version and strip .devN
        if release:
            patch += 1
            return f"{major}.{minor}.{patch}"

        if increment_type == 'major':
            major += 1
            minor = 0
            patch = 0
        elif increment_type == 'minor':
            minor += 1
            patch = 0
        elif increment_type == 'patch':
            if dev_part is not None:
                # If it's a dev version, just increment the dev number
                dev_part += 1
            else:
                # If it's a release, increment the patch number
                patch += 1

        new_base = f"{major}.{minor}.{patch}"
        if dev_part is not None:
            return f"{new_base}.dev{dev_part}"
        else:
            return new_base

    except (ValueError, IndexError):
        print(f"Warning: Could not parse base version '{base_version}'. Appending '.1'.")
        return f"{version}.1"

def main():
    """Main function to build and upload the package to PyPI."""
    parser = argparse.ArgumentParser(
        description="Build and upload CASSIA package to the official PyPI. Automatically increments version."
    )
    parser.add_argument(
        '--increment',
        choices=['major', 'minor', 'patch'],
        default='patch',
        help="Type of version increment (default: patch)."
    )
    parser.add_argument(
        '--version',
        help='Manually specify a version number, overriding the increment logic.'
    )
    parser.add_argument(
        '--release',
        action='store_true',
        help='Release official stable version (strips .devN suffix). E.g., 0.3.1.dev5 -> 0.3.1'
    )
    args = parser.parse_args()

    # Determine the new version
    if args.version:
        new_version = args.version
        print(f"Using manually specified version: {new_version}")
    else:
        # Change to script directory to find setup.py
        script_dir = Path(__file__).parent.resolve()
        os.chdir(script_dir)

        current_version = get_current_version()
        if not current_version:
            print("Error: Could not determine current version from setup.py", file=sys.stderr)
            sys.exit(1)

        new_version = increment_version(current_version, args.increment, release=args.release)
        print(f"Current version: {current_version}")
        if args.release:
            print(f"New version will be: {new_version} (OFFICIAL RELEASE)")
        else:
            print(f"New version will be: {new_version} (increment type: {args.increment})")

    # --- Confirmation Step ---
    print("\n" + "="*60)
    print("⚠️  WARNING: You are about to upload to the OFFICIAL PyPI repository! ⚠️")
    print("="*60)
    print(f"Package: CASSIA")
    print(f"Version: {new_version}")
    print("This action is permanent and cannot be undone.")
    
    confirm = input("Are you sure you want to continue? (yes/no): ")
    if confirm.lower() != 'yes':
        print("Upload cancelled by user.")
        sys.exit(0)

    # Ensure the script is run from the correct directory
    script_dir = Path(__file__).parent.resolve()
    os.chdir(script_dir)
    print(f"\nWorking directory: {os.getcwd()}")

    # --- Step 1: Build the package ---
    print("\n--- Step 1: Building package ---")
    build_script_path = script_dir / "update_and_build.py"
    if not build_script_path.exists():
        print(f"Error: Build script not found at {build_script_path}", file=sys.stderr)
        sys.exit(1)

    build_command = (
        f'python "{build_script_path}" --version {new_version} '
        '--clean --skip-install --force-reinstall'
    )
    run_command(build_command)

    # --- Step 2: Verify build artifacts ---
    print("\n--- Step 2: Verifying build artifacts ---")
    dist_dir = script_dir / "dist"
    if not dist_dir.exists() or not any(dist_dir.iterdir()):
        print("Error: 'dist' directory is empty or does not exist.", file=sys.stderr)
        print("Build step may have failed.", file=sys.stderr)
        sys.exit(1)
    
    print("Build artifacts found in 'dist/' directory.")

    # --- Step 3: Check for twine ---
    print("\n--- Step 3: Checking for twine ---")
    try:
        run_command("python -m twine --version")
    except subprocess.CalledProcessError:
        print("Error: 'twine' is not installed.", file=sys.stderr)
        print("Please install it using: pip install twine", file=sys.stderr)
        sys.exit(1)

    # --- Step 4: Upload to PyPI ---
    print("\n--- Step 4: Uploading to PyPI ---")

    if not PYPI_TOKEN:
        print("Error: PYPI_TOKEN environment variable is not set.", file=sys.stderr)
        print("Set it with: set PYPI_TOKEN=your-token-here (Windows)", file=sys.stderr)
        print("Or: export PYPI_TOKEN=your-token-here (Linux/Mac)", file=sys.stderr)
        sys.exit(1)

    import glob

    dist_files = sorted(glob.glob("dist/*"))
    if not dist_files:
        print("Error: No distribution files found in dist/.", file=sys.stderr)
        sys.exit(1)

    upload_env = os.environ.copy()
    upload_env["TWINE_USERNAME"] = "__token__"
    upload_env["TWINE_PASSWORD"] = PYPI_TOKEN

    print("Attempting to upload with API token via TWINE_PASSWORD environment variable...")

    try:
        run_command([sys.executable, "-m", "twine", "upload", *dist_files], env=upload_env)
    except subprocess.CalledProcessError:
        print("\nUpload failed. Please check your credentials and network.", file=sys.stderr)
        sys.exit(1)

    # --- Success Message ---
    print("\n" + "="*50)
    print("🎉 Successfully uploaded to PyPI! 🎉")
    print("="*50)
    print("\nThe new version should be available shortly.")
    print(f"You can check it at: https://pypi.org/project/CASSIA/{new_version}/")

if __name__ == "__main__":
    main() 