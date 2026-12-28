#' @import reticulate

# Use reticulate to import the CASSIA Python package
# All functions are exported at package level via __init__.py
py_cassia <- NULL

# =============================================================================
# Internal Diagnostic Functions for Setup Error Handling
# =============================================================================

# Get platform information for platform-specific error messages
.get_platform_info <- function() {
  list(
    os = .Platform$OS.type,
    system = Sys.info()["sysname"],
    is_windows = .Platform$OS.type == "windows",
    is_mac = Sys.info()["sysname"] == "Darwin",
    is_linux = Sys.info()["sysname"] == "Linux"
  )
}

# Check if Python is available on the system
.check_python_available <- function() {
  tryCatch({
    # First try py_discover_config (doesn't initialize Python)
    config <- reticulate::py_discover_config(required_module = NULL, use_environment = NULL)
    if (!is.null(config) && !is.null(config$python)) {
      return(list(available = TRUE, path = config$python, version = config$version))
    }

    # If py_discover_config fails, try to find Python in PATH
    # without initializing reticulate
    python_path <- Sys.which("python")
    if (python_path != "" && file.exists(python_path)) {
      # Get version by running python --version
      version_output <- tryCatch({
        system2(python_path, "--version", stdout = TRUE, stderr = TRUE)
      }, error = function(e) NULL)

      if (!is.null(version_output) && length(version_output) > 0) {
        # Parse version from output like "Python 3.10.11"
        version_match <- regmatches(version_output[1], regexpr("\\d+\\.\\d+", version_output[1]))
        if (length(version_match) > 0) {
          return(list(available = TRUE, path = python_path, version = version_match))
        }
      }
    }

    # Also try python3 on Unix-like systems
    python3_path <- Sys.which("python3")
    if (python3_path != "" && file.exists(python3_path)) {
      version_output <- tryCatch({
        system2(python3_path, "--version", stdout = TRUE, stderr = TRUE)
      }, error = function(e) NULL)

      if (!is.null(version_output) && length(version_output) > 0) {
        version_match <- regmatches(version_output[1], regexpr("\\d+\\.\\d+", version_output[1]))
        if (length(version_match) > 0) {
          return(list(available = TRUE, path = python3_path, version = version_match))
        }
      }
    }

    return(list(available = FALSE, path = NULL, version = NULL))
  }, error = function(e) {
    return(list(available = FALSE, path = NULL, version = NULL, error = e$message))
  })
}

# Check if Python version meets requirements (>= 3.9)
.check_python_version <- function(required_version = "3.9") {
  py_info <- .check_python_available()
  if (!py_info$available) {
    return(list(ok = FALSE, reason = "Python not found", current = NULL, required = required_version))
  }

  tryCatch({
    # Convert version to string if it's a package_version object
    version_str <- as.character(py_info$version)
    # Extract major.minor from version string (e.g., "3.10.1" -> c(3, 10))
    version_parts <- as.numeric(strsplit(version_str, "\\.")[[1]][1:2])
    required_parts <- as.numeric(strsplit(required_version, "\\.")[[1]][1:2])

    version_ok <- (version_parts[1] > required_parts[1]) ||
                  (version_parts[1] == required_parts[1] && version_parts[2] >= required_parts[2])

    return(list(ok = version_ok, current = version_str, required = required_version))
  }, error = function(e) {
    return(list(ok = FALSE, reason = e$message, current = as.character(py_info$version), required = required_version))
  })
}

# Detect a usable Python version for environment setup
.detect_python_version <- function(python_version = NULL) {
  # If user specified, honor it
  if (!is.null(python_version)) {
    return(python_version)
  }

  versions_found <- character(0)

  # Helper to add parsed major.minor string if present
  .add_version <- function(ver_string) {
    if (is.null(ver_string) || !nzchar(ver_string)) return()
    parts <- strsplit(as.character(ver_string), "\\.")[[1]]
    if (length(parts) >= 2) {
      versions_found <<- c(versions_found, paste(parts[1:2], collapse = "."))
    }
  }

  # Try reticulate discovery (non-initializing)
  detected <- tryCatch({
    cfg <- reticulate::py_discover_config(required_module = NULL, use_environment = NULL)
    cfg$version
  }, error = function(e) NULL)
  .add_version(detected)

  # Try python and python3 from PATH
  for (cmd in c("python", "python3")) {
    path <- Sys.which(cmd)
    if (!nzchar(path)) next
    ver_out <- tryCatch(system2(path, "--version", stdout = TRUE, stderr = TRUE), error = function(e) NULL)
    if (!is.null(ver_out) && length(ver_out) > 0) {
      ver_match <- regmatches(ver_out[1], regexpr("\\d+\\.\\d+", ver_out[1]))
      if (length(ver_match) > 0) .add_version(ver_match)
    }
  }

  # Choose highest detected version
  if (length(versions_found) > 0) {
    best <- as.character(max(package_version(versions_found)))
    if (package_version(best) < package_version("3.9")) {
      return("3.9")
    }
    return(best)
  }

  # Fallback
  "3.9"
}

# Check if environment managers (virtualenv/conda) are available
.check_env_managers_available <- function() {
  virtualenv_ok <- tryCatch({
    reticulate::virtualenv_list()
    TRUE
  }, error = function(e) FALSE)

  conda_ok <- tryCatch({
    conda_bin <- reticulate::conda_binary()
    !is.null(conda_bin) && file.exists(conda_bin)
  }, error = function(e) FALSE)

  list(
    virtualenv = virtualenv_ok,
    conda = conda_ok,
    any_available = virtualenv_ok || conda_ok
  )
}

# Error message templates with platform-specific fixes
.error_messages <- list(
  python_not_found = list(
    what = "Python is not installed or not found in your system PATH.",
    why = "CASSIA requires Python 3.9+ to run its cell annotation engine.",
    fix_windows = c(
      "1. Download Python from https://www.python.org/downloads/",
      "2. During installation, CHECK the box 'Add Python to PATH'",
      "3. Restart R/RStudio after installation",
      "4. Run: library(CASSIA)"
    ),
    fix_mac = c(
      "Option 1 - Using Homebrew (recommended):",
      "  Open Terminal and run: brew install python@3.10",
      "",
      "Option 2 - Download installer:",
      "  https://www.python.org/downloads/",
      "",
      "After installing, restart R/RStudio and run: library(CASSIA)"
    ),
    fix_linux = c(
      "Ubuntu/Debian:",
      "  sudo apt update && sudo apt install python3 python3-pip python3-venv",
      "",
      "CentOS/RHEL:",
      "  sudo yum install python3 python3-pip",
      "",
      "After installing, restart R/RStudio and run: library(CASSIA)"
    )
  ),

  python_version = list(
    what = "Your Python version is not compatible with CASSIA.",
    why = "CASSIA requires Python 3.9 or higher.",
    fix_windows = c(
      "1. Download Python 3.10+ from https://www.python.org/downloads/",
      "2. During installation, CHECK 'Add Python to PATH'",
      "3. You may need to uninstall the old Python version first",
      "4. Restart R/RStudio and run: library(CASSIA)"
    ),
    fix_mac = c(
      "1. Install Python 3.10+ using Homebrew:",
      "   brew install python@3.10",
      "",
      "2. Or download from https://www.python.org/downloads/",
      "3. Restart R/RStudio and run: library(CASSIA)"
    ),
    fix_linux = c(
      "Ubuntu/Debian:",
      "  sudo apt update && sudo apt install python3.10 python3.10-venv",
      "",
      "Or use pyenv to install a newer Python version.",
      "After installing, restart R/RStudio and run: library(CASSIA)"
    )
  ),

  no_env_manager = list(
    what = "Cannot create Python environment (no virtualenv or conda found).",
    why = "CASSIA needs an isolated Python environment to manage its dependencies.",
    fix_windows = c(
      "Option 1 - Install virtualenv (recommended):",
      "  Open Command Prompt and run: pip install virtualenv",
      "",
      "Option 2 - Install Miniconda:",
      "  Download from https://docs.conda.io/en/latest/miniconda.html",
      "",
      "After installing, restart R/RStudio and run: library(CASSIA)"
    ),
    fix_mac = c(
      "Option 1 - Install virtualenv:",
      "  pip3 install virtualenv",
      "",
      "Option 2 - Install Miniconda:",
      "  Download from https://docs.conda.io/en/latest/miniconda.html",
      "",
      "After installing, restart R/RStudio and run: library(CASSIA)"
    ),
    fix_linux = c(
      "Ubuntu/Debian:",
      "  sudo apt install python3-venv",
      "  # or: pip3 install virtualenv",
      "",
      "After installing, restart R/RStudio and run: library(CASSIA)"
    )
  ),

  env_setup_failed = list(
    what = "Failed to create the CASSIA Python environment.",
    why = "This may be due to permission issues or network problems.",
    fix_windows = c(
      "Try these solutions:",
      "",
      "1. Run R/RStudio as Administrator (one time only):",
      "   Right-click R/RStudio -> 'Run as administrator'",
      "   Then run: library(CASSIA)",
      "",
      "2. Check your internet connection (packages need to be downloaded)",
      "",
      "3. Try manually creating the environment:",
      "   Open Command Prompt and run:",
      "   python -m venv %USERPROFILE%\\.virtualenvs\\cassia_env"
    ),
    fix_mac = c(
      "Try these solutions:",
      "",
      "1. Check your internet connection",
      "",
      "2. Try manually creating the environment:",
      "   python3 -m venv ~/.virtualenvs/cassia_env",
      "",
      "3. If using conda:",
      "   conda create -n cassia_env python=3.10"
    ),
    fix_linux = c(
      "Try these solutions:",
      "",
      "1. Ensure python3-venv is installed:",
      "   sudo apt install python3-venv",
      "",
      "2. Check your internet connection",
      "",
      "3. Try manually creating the environment:",
      "   python3 -m venv ~/.virtualenvs/cassia_env"
    )
  ),

  package_install_failed = list(
    what = "Failed to install required Python packages.",
    why = "CASSIA needs packages like openai, pandas, and numpy to function.",
    fix_windows = c(
      "1. Check your internet connection",
      "",
      "2. If behind a corporate firewall, configure proxy in R:",
      "   Sys.setenv(http_proxy = 'http://your-proxy:port')",
      "   Sys.setenv(https_proxy = 'http://your-proxy:port')",
      "",
      "3. Try installing packages manually:",
      "   Open Command Prompt and run:",
      "   pip install openai pandas numpy anthropic requests matplotlib seaborn"
    ),
    fix_mac = c(
      "1. Check your internet connection",
      "",
      "2. Try installing packages manually:",
      "   pip3 install openai pandas numpy anthropic requests matplotlib seaborn"
    ),
    fix_linux = c(
      "1. Check your internet connection",
      "",
      "2. Try installing packages manually:",
      "   pip3 install openai pandas numpy anthropic requests matplotlib seaborn"
    )
  )
)

# Display formatted error message with platform-specific instructions
.show_setup_error <- function(error_type, details = NULL) {
  platform <- .get_platform_info()
  msg_template <- .error_messages[[error_type]]

  if (is.null(msg_template)) {
    warning("Unknown setup error occurred. Please check your Python installation.")
    return(invisible(NULL))
  }

  # Build the problem description
  problem_text <- msg_template$what
  if (!is.null(details)) {
    if (!is.null(details$current)) {
      problem_text <- paste0(problem_text, " (Found: Python ", details$current, ")")
    }
    if (!is.null(details$error)) {
      problem_text <- paste0(problem_text, "\nError: ", details$error)
    }
  }

  # Build formatted output
  lines <- c(
    "",
    "============================================================",
    "  CASSIA Setup Error",
    "============================================================",
    "",
    paste0("PROBLEM: ", problem_text),
    "",
    paste0("WHY THIS MATTERS: ", msg_template$why),
    "",
    "HOW TO FIX:",
    ""
  )

  # Add platform-specific instructions
  if (platform$is_windows) {
    lines <- c(lines, msg_template$fix_windows)
  } else if (platform$is_mac) {
    lines <- c(lines, msg_template$fix_mac)
  } else {
    lines <- c(lines, msg_template$fix_linux)
  }

  lines <- c(lines, "", "============================================================", "")

  # Print as a single message
  message(paste(lines, collapse = "\n"))
  invisible(NULL)
}

# =============================================================================
# Package Load Function
# =============================================================================

# Package-level variable to store load status for .onAttach messages
.cassia_load_status <- new.env(parent = emptyenv())

# Helper function to check if running during R CMD check
.is_cran_check <- function() {
  # R CMD INSTALL exposes these variables while testing whether an installed
  # package can be loaded. Never bootstrap Python during installation; normal
  # user sessions do not retain R_PACKAGE_DIR.
  if (identical(Sys.getenv("R_PACKAGE_NAME"), "CASSIA") &&
      nzchar(Sys.getenv("R_PACKAGE_DIR"))) return(TRUE)

  # Multiple ways to detect R CMD check environment
  if (!identical(Sys.getenv("NOT_CRAN"), "true")) {
    # Check for common R CMD check indicators
    if (nzchar(Sys.getenv("_R_CHECK_PACKAGE_NAME_"))) return(TRUE)
    if (nzchar(Sys.getenv("R_TESTS"))) return(TRUE)
    if (identical(Sys.getenv("R_CMD"), "true")) return(TRUE)
  }
  FALSE
}

.onLoad <- function(libname, pkgname) {

  # Initialize load status
  .cassia_load_status$message <- NULL
  .cassia_load_status$success <- FALSE
  .cassia_load_status$python_available <- FALSE

  # =========================================================================
  # Skip Python setup during R CMD check (CRAN policy)
  # =========================================================================
  if (.is_cran_check()) {
    .cassia_load_status$message <- "cran_check"
    return(invisible(NULL))
  }

  # =========================================================================
  # Set up the Python environment using a layered strategy (see
  # .setup_cassia_python below):
  #   Tier 0  Explicit user choice    (RETICULATE_PYTHON / set_python_env)
  #   Tier 1  Managed Python via uv    - default; downloads a correct-architecture
  #                                      interpreter and installs declared deps.
  #                                      Fixes arch mismatches such as an x86 venv
  #                                      created on Apple Silicon.
  #   Tier 2  Legacy virtualenv/conda  - fallback for offline / firewalled hosts.
  # All heavy lifting and error capture happen inside the helper so the package
  # always finishes loading even if every tier fails.
  # =========================================================================
  .setup_cassia_python()

  invisible(NULL)
}

# Python dependencies CASSIA needs. Kept in sync with the install_requires list
# in CASSIA_python/setup.py. Used by the managed-Python tier below.
.CASSIA_PY_DEPS <- c(
  "numpy>=1.21.0", "pandas>=1.3.0", "openai>=2.0.0", "anthropic>=0.125.0",
  "requests>=2.25.0", "matplotlib>=3.3.0", "seaborn>=0.11.0", "mygene>=3.2.0"
)

# Resolve and activate the Python environment for CASSIA, then import the
# bundled Python package into the `py_cassia` namespace object.
#
# Tries three strategies in priority order and stops at the first that works:
#   Tier 0  Explicit user choice  - respect RETICULATE_PYTHON or an environment
#           the user already selected (e.g. via set_python_env()).
#   Tier 1  Managed Python (uv)   - the default. reticulate downloads an
#           interpreter of the correct architecture and installs the declared
#           dependencies. This is what fixes the x86-on-Apple-Silicon mismatch.
#   Tier 2  Legacy environment    - the original hand-rolled virtualenv/conda
#           setup, used only when managed Python is unavailable (offline /
#           firewalled hosts, no internet to download from).
#
# reticulate can only initialise Python once per session, but a *failed*
# managed-Python attempt does NOT bind an interpreter (py_available() stays
# FALSE), so falling through to a later tier is safe. Returns invisibly TRUE on
# success, FALSE if every tier failed.
.setup_cassia_python <- function() {
  cassia_path <- system.file("python", package = "CASSIA")

  import_cassia <- function() {
    py_cassia <<- reticulate::import_from_path("CASSIA", path = cassia_path)
    invisible(TRUE)
  }
  mark_success <- function(method) {
    .cassia_load_status$success <- TRUE
    .cassia_load_status$python_available <- TRUE
    .cassia_load_status$env_method <- method
  }

  # ---- Tier 0: explicit user override -------------------------------------
  user_override <- nzchar(Sys.getenv("RETICULATE_PYTHON")) ||
    !is.null(getOption("CASSIA.env_name", default = NULL))
  if (user_override) {
    ok <- tryCatch({ import_cassia(); TRUE }, error = function(e) FALSE)
    if (ok) { mark_success("user"); return(invisible(TRUE)) }
    # otherwise fall through to managed / legacy
  }

  # ---- Tier 1: managed Python via uv (default) ----------------------------
  ok <- tryCatch({
    reticulate::py_require(.CASSIA_PY_DEPS)
    import_cassia()
    TRUE
  }, error = function(e) {
    .cassia_load_status$tier1_error <- conditionMessage(e)
    FALSE
  })
  if (ok) { mark_success("managed"); return(invisible(TRUE)) }

  # ---- Tier 2: legacy hand-rolled virtualenv / conda ----------------------
  ok <- tryCatch({
    env_name <- .get_env_name(NULL)
    env_exists <- .check_env_exists(env_name)
    if (env_exists$virtualenv) {
      reticulate::use_virtualenv(env_name, required = TRUE)
      options(CASSIA.env_name = env_name, CASSIA.env_method = "virtualenv")
    } else if (env_exists$conda) {
      reticulate::use_condaenv(env_name, required = TRUE)
      options(CASSIA.env_name = env_name, CASSIA.env_method = "conda",
              CASSIA.conda_env = env_name)
    } else {
      env_managers <- .check_env_managers_available()
      if (!env_managers$any_available) {
        .cassia_load_status$message <- "no_env_manager"
        stop("no virtualenv or conda available to create the legacy environment")
      }
      setup_cassia_env(conda_env = env_name)
    }
    import_cassia()
    TRUE
  }, error = function(e) {
    .cassia_load_status$tier2_error <- conditionMessage(e)
    FALSE
  })
  if (ok) { mark_success("legacy"); return(invisible(TRUE)) }

  # ---- All tiers failed ---------------------------------------------------
  if (is.null(.cassia_load_status$message)) {
    .cassia_load_status$message <- "setup_failed"
  }
  invisible(FALSE)
}

.onAttach <- function(libname, pkgname) {

  # Skip messages during R CMD check
  if (.is_cran_check()) {
    return(invisible(NULL))
  }

  # Display startup messages based on load status
  if (.cassia_load_status$success) {
    packageStartupMessage("CASSIA loaded successfully! Happy annotating!")
  } else if (!is.null(.cassia_load_status$message)) {
    # Show detailed setup instructions based on the specific issue
    if (.cassia_load_status$message == "python_not_found") {
      .show_python_not_found_message()
    } else if (.cassia_load_status$message == "python_version") {
      .show_python_version_message()
    } else if (.cassia_load_status$message == "no_env_manager") {
      .show_no_env_manager_message()
    } else if (.cassia_load_status$message == "setup_failed") {
      .show_setup_failed_message()
    } else if (.cassia_load_status$message == "retry_setup") {
      # Retry was attempted - if still not successful, show failed message
      if (!.cassia_load_status$success) {
        .show_setup_failed_message()
      } else {
        packageStartupMessage("CASSIA loaded successfully after retry! Happy annotating!")
      }
    } else if (.cassia_load_status$message == "env_setup") {
      packageStartupMessage("Setting up CASSIA Python environment...")
    } else {
      # Unknown error state - show generic message
      packageStartupMessage(
        "CASSIA loaded with warnings. Some features may not be available.\n",
        "Run setup_cassia_env() to set up the Python environment."
      )
    }
  }
}

# Helper function to show Python not found message with detailed instructions
.show_python_not_found_message <- function() {
  platform <- .get_platform_info()

  lines <- c(
    "",
    "===============================================================================",
    "  CASSIA: Python Not Found",
    "===============================================================================",
    "",
    "CASSIA requires Python 3.9+ to run. Python was not detected on your system.",
    "",
    "STEP-BY-STEP INSTALLATION:",
    ""
  )

  if (platform$is_windows) {
    lines <- c(lines,
      "  1. Download Python from: https://www.python.org/downloads/",
      "     (Choose Python 3.10 or 3.11 recommended)",
      "",
      "  2. Run the installer and IMPORTANT:",
      "     [x] Check 'Add Python to PATH' at the bottom of the installer!",
      "",
      "  3. Restart RStudio/R completely (close and reopen)",
      "",
      "  4. Run in R:",
      "     library(CASSIA)",
      "     setup_cassia_env()"
    )
  } else if (platform$is_mac) {
    lines <- c(lines,
      "  Option A - Using Homebrew (recommended):",
      "    1. Open Terminal",
      "    2. Run: brew install python@3.10",
      "    3. Restart RStudio/R",
      "    4. Run: library(CASSIA); setup_cassia_env()",
      "",
      "  Option B - Download installer:",
      "    1. Go to: https://www.python.org/downloads/",
      "    2. Download and install Python 3.10+",
      "    3. Restart RStudio/R",
      "    4. Run: library(CASSIA); setup_cassia_env()"
    )
  } else {
    lines <- c(lines,
      "  Ubuntu/Debian:",
      "    1. Open Terminal",
      "    2. Run: sudo apt update && sudo apt install python3 python3-pip python3-venv",
      "    3. Restart RStudio/R",
      "    4. Run: library(CASSIA); setup_cassia_env()",
      "",
      "  CentOS/RHEL:",
      "    1. Run: sudo yum install python3 python3-pip",
      "    2. Restart RStudio/R",
      "    3. Run: library(CASSIA); setup_cassia_env()"
    )
  }

  lines <- c(lines,
    "",
    "NEED HELP? Visit: https://github.com/ElliotXie/CASSIA",
    "===============================================================================",
    ""
  )

  packageStartupMessage(paste(lines, collapse = "\n"))
}

# Helper function to show Python version too old message
.show_python_version_message <- function() {
  platform <- .get_platform_info()
  py_info <- .check_python_available()
  current_version <- if (!is.null(py_info$version)) py_info$version else "unknown"

  lines <- c(
    "",
    "===============================================================================",
    "  CASSIA: Python Version Too Old",
    "===============================================================================",
    "",
    paste0("Found Python ", current_version, ", but CASSIA requires Python 3.9 or higher."),
    "",
    "STEP-BY-STEP UPGRADE:",
    ""
  )

  if (platform$is_windows) {
    lines <- c(lines,
      "  1. Download Python 3.10+ from: https://www.python.org/downloads/",
      "",
      "  2. Run the installer:",
      "     [x] Check 'Add Python to PATH'",
      "     You may need to uninstall old Python first, or the new version will",
      "     be added alongside the old one.",
      "",
      "  3. Restart RStudio/R completely",
      "",
      "  4. Verify in R: system('python --version')",
      "",
      "  5. Run: library(CASSIA); setup_cassia_env()"
    )
  } else if (platform$is_mac) {
    lines <- c(lines,
      "  Using Homebrew:",
      "    1. brew install python@3.10",
      "    2. brew link python@3.10",
      "    3. Restart RStudio/R",
      "    4. Run: library(CASSIA); setup_cassia_env()",
      "",
      "  Or download from: https://www.python.org/downloads/"
    )
  } else {
    lines <- c(lines,
      "  Ubuntu/Debian:",
      "    1. sudo apt update",
      "    2. sudo apt install python3.10 python3.10-venv",
      "    3. Restart RStudio/R",
      "    4. Run: library(CASSIA); setup_cassia_env()",
      "",
      "  Or use pyenv to manage multiple Python versions."
    )
  }

  lines <- c(lines,
    "",
    "===============================================================================",
    ""
  )

  packageStartupMessage(paste(lines, collapse = "\n"))
}

# Helper function to show no environment manager message
.show_no_env_manager_message <- function() {
  platform <- .get_platform_info()

  lines <- c(
    "",
    "===============================================================================",
    "  CASSIA: Cannot Create Python Environment",
    "===============================================================================",
    "",
    "Python is installed, but CASSIA cannot create an isolated environment.",
    "This is needed to manage Python packages without affecting your system.",
    "",
    "STEP-BY-STEP FIX:",
    ""
  )

  if (platform$is_windows) {
    lines <- c(lines,
      "  Option A - Install virtualenv (simplest):",
      "    1. Open Command Prompt (cmd)",
      "    2. Run: pip install virtualenv",
      "    3. Restart RStudio/R",
      "    4. Run: library(CASSIA); setup_cassia_env()",
      "",
      "  Option B - Install Miniconda:",
      "    1. Download from: https://docs.conda.io/en/latest/miniconda.html",
      "    2. Install with default options",
      "    3. Restart RStudio/R",
      "    4. Run: library(CASSIA); setup_cassia_env()"
    )
  } else if (platform$is_mac) {
    lines <- c(lines,
      "  Option A - Install virtualenv:",
      "    1. Open Terminal",
      "    2. Run: pip3 install virtualenv",
      "    3. Restart RStudio/R",
      "    4. Run: library(CASSIA); setup_cassia_env()",
      "",
      "  Option B - Install Miniconda:",
      "    1. Download from: https://docs.conda.io/en/latest/miniconda.html",
      "    2. Install and follow prompts",
      "    3. Restart RStudio/R"
    )
  } else {
    lines <- c(lines,
      "  Ubuntu/Debian:",
      "    1. sudo apt install python3-venv",
      "    2. Restart RStudio/R",
      "    3. Run: library(CASSIA); setup_cassia_env()",
      "",
      "  Alternative: pip3 install virtualenv"
    )
  }

  lines <- c(lines,
    "",
    "===============================================================================",
    ""
  )

  packageStartupMessage(paste(lines, collapse = "\n"))
}

# Helper function to show setup failed message
.show_setup_failed_message <- function() {
  platform <- .get_platform_info()
  error_detail <- .cassia_load_status$error

  lines <- c(
    "",
    "===============================================================================",
    "  CASSIA: Python Environment Setup Failed",
    "===============================================================================",
    "",
    "Python is installed but CASSIA couldn't set up its environment.",
    if (!is.null(error_detail)) paste0("Error: ", error_detail) else NULL,
    "",
    "TROUBLESHOOTING STEPS:",
    "",
    "  1. Try running setup manually:",
    "     setup_cassia_env()",
    ""
  )

  if (platform$is_windows) {
    lines <- c(lines,
      "  2. If permission error, try running RStudio as Administrator (once)",
      "",
      "  3. Check internet connection (packages need to download)",
      "",
      "  4. Manual installation (if above fails):",
      "     Open Command Prompt and run:",
      "     pip install openai pandas numpy anthropic requests matplotlib seaborn"
    )
  } else {
    lines <- c(lines,
      "  2. Check internet connection (packages need to download)",
      "",
      "  3. Manual installation (if above fails):",
      "     Open Terminal and run:",
      "     pip3 install openai pandas numpy anthropic requests matplotlib seaborn"
    )
  }

  lines <- c(lines,
    "",
    "  After manual installation, restart R and run:",
    "  library(CASSIA)",
    "",
    "===============================================================================",
    ""
  )

  packageStartupMessage(paste(lines, collapse = "\n"))
}

# =============================================================================
# Python Requirement Check for Function Calls
# =============================================================================

#' Check if Python environment is ready and stop with helpful message if not
#' @keywords internal
.require_python <- function(func_name = NULL) {
  if (is.null(py_cassia)) {
    # Determine the specific issue
    py_check <- .check_python_available()

    # Build the error message
    func_context <- if (!is.null(func_name)) paste0("Cannot run ", func_name, "(): ") else ""

    platform <- .get_platform_info()

    if (!py_check$available) {
      # Python not installed
      lines <- c(
        "",
        "===============================================================================",
        paste0("  CASSIA Error: Python Not Installed"),
        "===============================================================================",
        "",
        paste0(func_context, "Python is required but not found on your system."),
        "",
        "QUICK FIX:",
        ""
      )

      if (platform$is_windows) {
        lines <- c(lines,
          "  1. Download Python 3.10+ from: https://www.python.org/downloads/",
          "     IMPORTANT: Check 'Add Python to PATH' during installation!",
          "",
          "  2. Restart RStudio completely",
          "",
          "  3. Run these commands:",
          "     library(CASSIA)",
          "     setup_cassia_env()",
          "     setLLMApiKey('your-api-key', provider = 'openrouter')"
        )
      } else if (platform$is_mac) {
        lines <- c(lines,
          "  1. Install Python: brew install python@3.10",
          "     (Or download from https://www.python.org/downloads/)",
          "",
          "  2. Restart RStudio",
          "",
          "  3. Run: library(CASSIA); setup_cassia_env()"
        )
      } else {
        lines <- c(lines,
          "  1. Install Python:",
          "     sudo apt update && sudo apt install python3 python3-pip python3-venv",
          "",
          "  2. Restart RStudio",
          "",
          "  3. Run: library(CASSIA); setup_cassia_env()"
        )
      }
    } else {
      # Python installed but environment not set up
      version_check <- .check_python_version("3.9")

      if (!version_check$ok) {
        lines <- c(
          "",
          "===============================================================================",
          "  CASSIA Error: Python Version Too Old",
          "===============================================================================",
          "",
          paste0(func_context, "Found Python ", version_check$current,
                " but CASSIA requires Python 3.9+."),
          "",
          "QUICK FIX:",
          "",
          "  1. Install Python 3.10+ from: https://www.python.org/downloads/",
          "  2. Restart RStudio",
          "  3. Run: library(CASSIA); setup_cassia_env()"
        )
      } else {
        # Python OK but environment not configured
        lines <- c(
          "",
          "===============================================================================",
          "  CASSIA Error: Python Environment Not Set Up",
          "===============================================================================",
          "",
          paste0(func_context, "Python is installed but CASSIA environment is not configured."),
          "",
          "QUICK FIX - Run these commands in R:",
          "",
          "  # Step 1: Set up Python environment (one-time setup)",
          "  setup_cassia_env()",
          "",
          "  # Step 2: Set your API key",
          "  setLLMApiKey('your-api-key', provider = 'openrouter')",
          "",
          "  # Step 3: Now you can run CASSIA functions",
          if (!is.null(func_name)) paste0("  ", func_name, "(...)") else "  runCASSIA_batch(...)"
        )
      }
    }

    lines <- c(lines,
      "",
      "NEED HELP? Visit: https://github.com/ElliotXie/CASSIA",
      "==============================================================================="
    )

    stop(paste(lines, collapse = "\n"), call. = FALSE)
  }

  invisible(TRUE)
}

# Helper function to try virtualenv setup
.try_virtualenv_setup <- function(env_name, python_version, pip_packages) {
  tryCatch({
    # Check if virtualenv already exists
    existing_envs <- tryCatch(reticulate::virtualenv_list(), error = function(e) character(0))

    if (!env_name %in% existing_envs) {
      # Create virtualenv with specified Python version
      # The 'version' parameter uses virtualenv_starter() to find a suitable Python
      reticulate::virtualenv_create(envname = env_name, version = python_version)
    }

    # Use the virtualenv
    reticulate::use_virtualenv(env_name, required = TRUE)

    # Install packages
    reticulate::virtualenv_install(envname = env_name, packages = pip_packages)

    # Set options to track the environment and method
    options(CASSIA.env_name = env_name)
    options(CASSIA.env_method = "virtualenv")

    message("Successfully set up CASSIA environment using virtualenv: ", env_name)
    return(TRUE)

  }, error = function(e) {
    warning("Virtualenv setup failed: ", e$message)
    return(FALSE)
  })
}

# Helper function to try conda setup (current logic)
.try_conda_setup <- function(conda_env, python_version, pip_packages) {
  tryCatch({
    # Check if conda environment exists
    existing_envs <- tryCatch(reticulate::conda_list()$name, error = function(e) character(0))

    if (!conda_env %in% existing_envs) {
      # Create conda environment with specified Python version
      reticulate::conda_create(envname = conda_env, packages = paste0("python=", python_version))
    }
    
    # Use the conda environment
    reticulate::use_condaenv(conda_env, required = TRUE)
    
    # Install packages
    reticulate::py_install(pip_packages, pip = TRUE)
    
    # Set options to track the environment and method
    options(CASSIA.env_name = conda_env)
    options(CASSIA.env_method = "conda")
    
    message("Successfully set up CASSIA environment using conda: ", conda_env)
    return(TRUE)
    
  }, error = function(e) {
    warning("Conda setup failed: ", e$message)
    return(FALSE)
  })
}

# Helper function to get environment name
.get_env_name <- function(env_name) {
  if (is.null(env_name)) {
    # Check for existing environment name from options
    existing_env <- getOption("CASSIA.env_name", default = NULL)
    if (!is.null(existing_env)) {
      return(existing_env)
    }
    # Fall back to legacy conda env option
    return(getOption("CASSIA.conda_env", default = "cassia_env"))
  }
  return(env_name)
}

# Helper function to check if environment exists
.check_env_exists <- function(env_name) {
  # Check virtualenv
  virtualenv_exists <- tryCatch({
    existing_virtualenvs <- reticulate::virtualenv_list()
    env_name %in% existing_virtualenvs
  }, error = function(e) FALSE)
  
  # Check conda
  conda_exists <- tryCatch({
    existing_condas <- reticulate::conda_list()$name
    env_name %in% existing_condas
  }, error = function(e) FALSE)
  
  return(list(virtualenv = virtualenv_exists, conda = conda_exists))
}

#' Set up CASSIA Python Environment
#'
#' This function sets up the required Python environment for CASSIA.
#' It can be used to create a new environment or update an existing one.
#' By default, it tries virtualenv first (simpler, more reliable), then falls back to conda.
#' 
#' @param conda_env The name of the environment to use. If NULL, uses the default from package configuration.
#' @param python_version The Python version to use. Default is NULL (auto-detect
#'   an installed Python >= 3.9; falls back to "3.9" if none detected).
#' @param pip_packages A character vector of pip packages to install.
#' @param method The method to use for environment setup. Options: "auto" (try virtualenv first, then conda), "virtualenv", "conda". Default is "auto".
#'
#' @return Invisible NULL. Called for side effects.
#' @export
setup_cassia_env <- function(conda_env = NULL, python_version = NULL,
                           pip_packages = c("openai", "pandas", "numpy",
                                          "requests", "anthropic", "matplotlib", "seaborn", "mygene"),
                           method = "auto") {
  
  # Get environment name
  env_name <- .get_env_name(conda_env)

  # Detect Python version if not provided explicitly
  python_version <- .detect_python_version(python_version)
  
  # Validate method parameter
  if (!method %in% c("auto", "virtualenv", "conda")) {
    stop("Method must be one of: 'auto', 'virtualenv', 'conda'")
  }
  
  # Check if environment already exists
  env_exists <- .check_env_exists(env_name)
  
  success <- FALSE
  
  if (method == "auto") {
    # Try virtualenv first, then conda
    if (env_exists$virtualenv) {
      message("Using existing virtualenv: ", env_name)
      success <- .try_virtualenv_setup(env_name, python_version, pip_packages)
    } else if (env_exists$conda) {
      message("Using existing conda environment: ", env_name)
      success <- .try_conda_setup(env_name, python_version, pip_packages)
    } else {
      # Neither exists, try to create virtualenv first
      message("Creating new environment. Trying virtualenv first...")
      success <- .try_virtualenv_setup(env_name, python_version, pip_packages)
      
      if (!success) {
        message("Virtualenv failed. Trying conda as fallback...")
        success <- .try_conda_setup(env_name, python_version, pip_packages)
      }
    }
  } else if (method == "virtualenv") {
    success <- .try_virtualenv_setup(env_name, python_version, pip_packages)
  } else if (method == "conda") {
    success <- .try_conda_setup(env_name, python_version, pip_packages)
  }
  
  if (!success) {
    stop("Failed to set up CASSIA Python environment with method: ", method)
  }
  
  # Maintain backward compatibility - keep the old conda_env option
  if (getOption("CASSIA.env_method", default = "conda") == "conda") {
    options(CASSIA.conda_env = env_name)
  }
  
  invisible(NULL)
}


#' Set API Key for LLM Provider
#'
#' @param api_key Character string containing the API key. Optional for localhost URLs (local LLMs like Ollama).
#' @param provider Character string specifying the provider ('openai', 'anthropic', 'openrouter', or an HTTP URL for custom endpoints)
#' @param persist Logical indicating whether to save the key to .Renviron (default: FALSE)
#' @return Invisible NULL. Called for side effects.
#' @export
setLLMApiKey <- function(api_key = NULL, provider = "anthropic", persist = FALSE) {
  # Set environment variable based on provider
  if (provider == "openai") {
    if (is.null(api_key)) stop("API key is required for OpenAI provider")
    Sys.setenv(OPENAI_API_KEY = api_key)
    env_var_name <- "OPENAI_API_KEY"
  } else if (provider == "anthropic") {
    if (is.null(api_key)) stop("API key is required for Anthropic provider")
    Sys.setenv(ANTHROPIC_API_KEY = api_key)
    env_var_name <- "ANTHROPIC_API_KEY"
  } else if (provider == "openrouter") {
    if (is.null(api_key)) stop("API key is required for OpenRouter provider")
    Sys.setenv(OPENROUTER_API_KEY = api_key)
    env_var_name <- "OPENROUTER_API_KEY"
  } else if (startsWith(provider, "http")) {
    # Handle custom HTTP endpoints
    # For localhost URLs, API key is optional (local LLMs like Ollama don't need auth)
    is_localhost <- grepl("localhost|127\\.0\\.0\\.1", provider, ignore.case = TRUE)
    if (is.null(api_key) || api_key == "") {
      if (is_localhost) {
        api_key <- "ollama"  # Placeholder for local LLMs
      } else {
        stop("API key is required for remote custom endpoints")
      }
    }
    Sys.setenv(CUSTOMIZED_API_KEY = api_key)
    env_var_name <- "CUSTOMIZED_API_KEY"
  } else {
    stop("Unsupported provider. Use 'openai', 'anthropic', 'openrouter', or an HTTP URL for custom endpoints")
  }
  
  # Set API key in Python CASSIA if available
  if (!is.null(py_cassia)) {
    py_cassia$set_api_key(api_key, provider)
  }

  # Validate the API key immediately (optional, non-blocking)
  # Skip validation for custom HTTP endpoints
  if (!is.null(py_cassia) && !startsWith(provider, "http")) {
    tryCatch({
      validation_provider <- switch(provider,
        "openai" = "openai",
        "anthropic" = "anthropic",
        "openrouter" = "openrouter",
        NULL
      )
      if (!is.null(validation_provider)) {
        is_valid <- py_cassia$validate_api_keys(
          provider = validation_provider,
          api_key = api_key,
          verbose = FALSE
        )
        if (!isTRUE(is_valid)) {
          warning("API key validation failed. The key may be invalid or the provider may be unreachable.",
                  call. = FALSE)
        }
      }
    }, error = function(e) {
      # Validation failed but don't block - key might still work
      message("Note: Could not validate API key: ", e$message)
    })
  }

  # Persist to .Renviron if requested
  if (persist) {
    renviron_path <- path.expand("~/.Renviron")

    # Read existing content
    if (file.exists(renviron_path)) {
      lines <- readLines(renviron_path)
      # Remove existing entry if present
      lines <- lines[!grepl(paste0("^", env_var_name, "="), lines)]
    } else {
      lines <- character()
    }

    # Add new entry
    lines <- c(lines, paste0(env_var_name, "='", api_key, "'"))

    # Write back to .Renviron
    writeLines(lines, renviron_path)

    # Reload .Renviron (wrapped in tryCatch for Windows compatibility)
    tryCatch({
      readRenviron("~/.Renviron")
    }, error = function(e) {
      message("Note: Could not reload .Renviron file. You may need to restart R for the API key to take effect.")
    })

    message("API key has been saved to .Renviron and will be loaded in future sessions")
  }

  invisible(NULL)
}


#' Set OpenAI API Key
#'
#' @param api_key Character string containing the OpenAI API key
#' @param persist Logical indicating whether to save the key to .Renviron (default: FALSE)
#' @return Invisible NULL. Called for side effects.
#' @export
set_openai_api_key <- function(api_key, persist = FALSE) {
  setLLMApiKey(api_key, provider = "openai", persist = persist)
}


#' Set Anthropic API Key
#'
#' @param api_key Character string containing the Anthropic API key
#' @param persist Logical indicating whether to save the key to .Renviron (default: FALSE)
#' @return Invisible NULL. Called for side effects.
#' @export
setAnthropicApiKey <- function(api_key, persist = FALSE) {
  setLLMApiKey(api_key, provider = "anthropic", persist = persist)
}


#' Set OpenRouter API Key
#'
#' @param api_key Character string containing the OpenRouter API key
#' @param persist Logical indicating whether to save the key to .Renviron (default: FALSE)
#' @return Invisible NULL. Called for side effects.
#' @export
setOpenRouterApiKey <- function(api_key, persist = FALSE) {
  setLLMApiKey(api_key, provider = "openrouter", persist = persist)
}


#' Reset recorded LLM usage for the current R/Python session
#'
#' Clears CASSIA's in-process usage log. This is useful before running a
#' benchmark or a batch annotation when you want cost/token accounting for only
#' that run.
#'
#' @return Invisible NULL.
#' @export
resetLLMUsageLog <- function() {
  .require_python("resetLLMUsageLog")
  py_cassia$reset_llm_usage_log()
  invisible(NULL)
}


#' Get recorded LLM usage calls for the current R/Python session
#'
#' @return A list of request-level usage records.
#' @export
getLLMUsageLog <- function() {
  .require_python("getLLMUsageLog")
  reticulate::py_to_r(py_cassia$get_llm_usage_log())
}


#' Get a summary of recorded LLM token usage and provider cost
#'
#' Cost units are provider-native. For OpenRouter, CASSIA records the `cost`
#' field returned by OpenRouter's API usage object.
#'
#' @param reset Logical. Whether to clear the usage log after reading it.
#' @return A list with request count, token counts, cost, and per-model totals.
#' @export
getLLMUsageSummary <- function(reset = FALSE) {
  .require_python("getLLMUsageSummary")
  reticulate::py_to_r(py_cassia$get_llm_usage_summary(reset = reset))
}


#' Set API Proxy for Regions Where US Providers Are Blocked
#'
#' Routes all CASSIA API calls through a Cloudflare Worker proxy.
#' Users still provide their own API keys (BYOK) — only network traffic is relayed.
#'
#' The proxy is off by default. Turn it on with set_proxy("china") and off again with
#' set_proxy(NULL).
#'
#' @param proxy Character string specifying the proxy preset (e.g., "china"), or NULL to disable.
#' @return Invisible NULL. Called for side effects.
#' @export
#' @examples
#' \dontrun{
#' set_proxy("china")   # Route API calls through the proxy
#' set_proxy(NULL)      # Back to direct connections
#' }
set_proxy <- function(proxy = NULL) {
  .require_python("set_proxy")
  py_cassia$set_proxy(proxy)
  if (!is.null(proxy)) {
    message(paste0("CASSIA proxy set to '", proxy, "'. All API calls will be routed through the proxy."))
  } else {
    message("CASSIA proxy disabled. API calls will use direct connections.")
  }
  invisible(NULL)
}




#' Run Cell Type Analysis
#'
#' @param model Character string specifying the model to use.
#' @param temperature Numeric value for temperature parameter.
#' @param marker_list Marker input. Normally a marker-gene vector/string. When
#'   `mode = "fused_boost"`, pass the raw target-vs-rest marker data frame or CSV path.
#' @param tissue Character string specifying the tissue type.
#' @param species Character string specifying the species.
#' @param additional_info Additional information as a character string.
#' @param provider AI provider to use ('openai', 'anthropic', or 'openrouter', default='openai')
#'
#' @param validator_involvement Validator involvement level: "v0" for high involvement (stronger validation), "v1" for moderate involvement (default: "v1")
#' @param use_reference Logical. Whether to use reference-based annotation for complex cases (default: FALSE)
#' @param reasoning Reasoning effort level: "high", "medium", or "low". Default: NULL (no extended reasoning)
#' @param proxy Proxy preset for regions where US API providers are blocked. Set to "china" to route through Cloudflare proxy. Default: NULL (direct connection).
#' @param mode Annotation workflow: `"standard"` or `"fused_boost"`.
#' @param cluster_name Cluster identifier in the raw marker table. Required when `mode = "fused_boost"`.
#' @param output_name Optional Fused Boost output base name. Generated automatically when NULL.
#' @param boost_iterations Maximum active marker-query rounds (default: 5).
#' @return Standard annotation output when `mode = "standard"`; a structured
#'   Fused Boost result with reports and usage/cost metadata when `mode = "fused_boost"`.
#' @export
runCASSIA <- function(model = "openai/gpt-6.1-terra", temperature = 0, marker_list, tissue, species, additional_info = NULL, provider = "openrouter", validator_involvement = "v1", use_reference = FALSE, reasoning = NULL, proxy = NULL,
                      mode = "standard", cluster_name = NULL, output_name = NULL, boost_iterations = 5) {
  # Convert marker_list to character vector if it's a data frame
  if (is.data.frame(marker_list)) {
    if (identical(mode, "fused_boost")) {
      if ("cluster" %in% names(marker_list) && is.factor(marker_list[["cluster"]])) {
        marker_list[["cluster"]] <- as.character(marker_list[["cluster"]])
      }
      marker_list <- reticulate::r_to_py(marker_list, convert = TRUE)
    } else {
      # Try common column names for standard marker-gene input
      if ("gene" %in% names(marker_list)) {
        marker_list <- as.character(marker_list$gene)
      } else if ("Gene" %in% names(marker_list)) {
        marker_list <- as.character(marker_list$Gene)
      } else if ("marker" %in% names(marker_list)) {
        marker_list <- as.character(marker_list$marker)
      } else if ("Marker" %in% names(marker_list)) {
        marker_list <- as.character(marker_list$Marker)
      } else {
        marker_list <- as.character(marker_list[[1]])
      }
    }
  }

  tryCatch({
    result <- py_cassia$runCASSIA(
      model = model,
      temperature = temperature,
      marker_list = marker_list,
      tissue = tissue,
      species = species,
      additional_info = additional_info,
      provider = provider,
      validator_involvement = validator_involvement,
      use_reference = use_reference,
      reasoning = reasoning,
      proxy = proxy,
      mode = mode,
      cluster_name = if (is.null(cluster_name)) NULL else as.character(cluster_name),
      output_name = output_name,
      boost_iterations = as.integer(boost_iterations)
    )

    if (identical(mode, "fused_boost")) {
      if (inherits(result, "python.builtin.object")) {
        result <- reticulate::py_to_r(result)
      }
      return(result)
    }

    # Convert structured_output (result[[1]])
    structured_output <- as.list(result[[1]])

    # Convert conversation_history (result[[2]])
    conversation_history <- lapply(result[[2]], function(entry) {
      if (is.list(entry) && length(entry) == 2) {
        list(agent = as.character(entry[[1]]), message = as.character(entry[[2]]))
      } else {
        warning("Unexpected entry structure in conversation_history")
        list(agent = "Unknown", message = "Conversion failed")
      }
    })

    # Convert reference_info (result[[3]])
    reference_info <- as.list(result[[3]])

    # Return flattened result with main fields accessible directly
    # Also include nested structured_output for backward compatibility
    return(list(
      main_cell_type = structured_output$main_cell_type,
      sub_cell_types = structured_output$sub_cell_types,
      possible_mixed_cell_types = structured_output$possible_mixed_cell_types,
      num_markers = structured_output$num_markers,
      iterations = structured_output$iterations,
      structured_output = structured_output,
      conversation_history = conversation_history,
      reference_info = reference_info
    ))
  }, error = function(e) {
    error_msg <- paste("Error in runCASSIA:", e$message, "\n",
                       "Python traceback:", reticulate::py_last_error())
    stop(error_msg)
  })
}

#' Run Cell Type Analysis Multiple Times
#'
#' @param n Number of times to run the analysis.
#' @param tissue Character string specifying the tissue type.
#' @param species Character string specifying the species.
#' @param additional_info Additional information as a character string.
#' @param temperature Numeric value for temperature parameter. Default: 0.3 (updated to match Python).
#' @param marker_list List of marker genes.
#' @param model Character string specifying the model to use.
#' @param max_workers Maximum number of workers for parallel processing.
#' @param provider AI provider to use ('openai', 'anthropic', or 'openrouter')
#' @param validator_involvement Validator involvement level: "v0" for high involvement (stronger validation), "v1" for moderate involvement (default: "v1")
#' @param use_reference Logical. Whether to use reference-based annotation for complex cases (default: FALSE)
#' @param reasoning Reasoning effort level: "high", "medium", or "low". Default: NULL (no extended reasoning)
#'
#' @return A list containing results from multiple runs, each with analysis_result, conversation_history, and reference_info.
#' @export
runCASSIA_n_times <- function(n, tissue, species, additional_info, temperature = 0.3, marker_list,
                           model = "openai/gpt-6.1-terra", max_workers = 10, provider = "openrouter", validator_involvement = "v1", use_reference = FALSE, reasoning = NULL) {
  tryCatch({
    result <- py_cassia$runCASSIA_n_times(
      n = as.integer(n),
      tissue = tissue,
      species = species,
      additional_info = additional_info,
      temperature = as.numeric(temperature),
      marker_list = marker_list,
      model = model,
      max_workers = as.integer(max_workers),
      provider = provider,
      validator_involvement = validator_involvement,
      use_reference = use_reference,
      reasoning = reasoning
    )

    # Convert the result to an R list
    converted_result <- lapply(seq_len(n), function(i) {
      run_result <- result[[as.character(i-1)]]  # Python uses 0-based indexing
      list(
        analysis_result = list(
          main_cell_type = run_result[[1]]$main_cell_type,
          sub_cell_types = run_result[[1]]$sub_cell_types,
          possible_mixed_cell_types = run_result[[1]]$possible_mixed_cell_types,
          num_markers = run_result[[1]]$num_markers,
          iterations = run_result[[1]]$iterations
        ),
        conversation_history = lapply(run_result[[2]], function(entry) {
          list(agent = entry[[1]], message = entry[[2]])
        }),
        reference_info = as.list(run_result[[3]])
      )
    })

    names(converted_result) <- as.character(seq_len(n) - 1)  # Match Python's 0-based indexing
    return(converted_result)
  }, error = function(e) {
    error_msg <- paste("Error in runCASSIA_n_times:", e$message, "\n",
                       "Python traceback:", reticulate::py_last_error())
    stop(error_msg)
  })
}




#' Process Cell Type Analysis Results
#'
#' @param tissue Character string specifying the tissue type.
#' @param species Character string specifying the species.
#' @param additional_info Additional information as a character string.
#' @param temperature Numeric value for temperature parameter.
#' @param marker_list List of marker genes.
#' @param model Character string specifying the model to use.
#' @param max_workers Maximum number of workers for parallel processing.
#' @param n Number of times to run the analysis.
#' @param provider AI provider to use ('openai', 'anthropic', or 'openrouter')
#' @param validator_involvement Validator involvement level: "v0" for high involvement (stronger validation), "v1" for moderate involvement (default: "v1")
#' @param use_reference Logical. Whether to use reference-based annotation for complex cases (default: FALSE)
#' @param generate_report Logical. Whether to generate an HTML report (default: TRUE)
#' @param report_output_path Character string. Path to save the HTML report (default: 'uq_report.html')
#'
#' @return A list containing processed results including variance analysis.
#' @export
runCASSIA_n_times_similarity_score <- function(tissue, species, additional_info, temperature = 0.3, marker_list, model = "openai/gpt-6.1-terra", max_workers, n, provider = "openrouter", validator_involvement = "v1", use_reference = FALSE, generate_report = TRUE, report_output_path = NULL) {
  tryCatch({
    # Call the Python function with the new parameter structure
    processed_results <- py_cassia$runCASSIA_n_times_similarity_score(
      tissue = tissue,
      species = species,
      additional_info = additional_info,
      temperature = as.numeric(temperature),
      marker_list = marker_list,
      model = model,
      max_workers = as.integer(max_workers),
      n = as.integer(n),
      provider = provider,
      validator_involvement = validator_involvement,
      use_reference = use_reference,
      generate_report = generate_report,
      report_output_path = report_output_path
    )
    
    # Convert the processed results back to R
    r_results <- list(
      unified_results = as.character(processed_results$unified_results),
      consensus_types = list(
        general = as.character(processed_results$consensus_types[[1]]),
        sub = as.character(processed_results$consensus_types[[2]])
      ),
      general_celltype_llm = as.character(processed_results$general_celltype_llm),
      sub_celltype_llm = as.character(processed_results$sub_celltype_llm),
      Possible_mixed_celltypes_llm = as.list(processed_results$Possible_mixed_celltypes_llm),
      similarity_score = as.numeric(processed_results$similarity_score),
      original_results = lapply(processed_results$original_results, function(x) as.character(x)),
      llm_response = as.character(processed_results$llm_response)
    )
    
    return(r_results)
  }, error = function(e) {
    error_msg <- paste("Error in runCASSIA_n_times_similarity_score:", e$message, "\n",
                       "Python traceback:", reticulate::py_last_error())
    stop(error_msg)
  })
}







# Convert an R marker_filters argument to what the Python side expects.
.cassia_marker_filters <- function(marker_filters) {
  if (is.null(marker_filters)) return(NULL)
  if (isFALSE(marker_filters)) return(FALSE)
  if (!is.list(marker_filters) && !is.numeric(marker_filters) && !is.logical(marker_filters)) {
    stop("marker_filters must be NULL, FALSE, or a named list such as list(max_p_val_adj = 0.05)")
  }
  marker_filters <- as.list(marker_filters)
  if (is.null(names(marker_filters)) || any(names(marker_filters) == "")) {
    stop("marker_filters must be a named list, e.g. list(min_log2fc = 0.5, min_pct = NA)")
  }
  values <- lapply(marker_filters, function(v) {
    if (is.null(v) || (length(v) == 1 && is.na(v))) reticulate::py_none() else as.numeric(v)
  })
  reticulate::py_dict(names(values), unname(values))
}

#' Run Cell Type Analysis Batch
#'
#' @param marker A data frame or path to the CSV file containing marker data.
#' @param output_name Name of the output JSON file.
#' @param model Character string specifying the model to use.
#' @param temperature Numeric value for temperature parameter.
#' @param tissue Character string specifying the tissue type.
#' @param species Character string specifying the species.
#' @param additional_info Additional information as a character string.
#' @param celltype_column Name of the column containing cell types.
#' @param gene_column_name Name of the column containing gene names.
#' @param max_workers Maximum number of workers for parallel processing.
#' @param provider AI provider to use ('openai', 'anthropic', or 'openrouter')
#' @param n_genes Number of top genes to use (default: 50)
#' @param max_retries Maximum number of retries for failed analyses (default: 1)
#' @param validator_involvement Validator involvement level: "v0" for high involvement (stronger validation), "v1" for moderate involvement (default: "v1")
#' @param ranking_method Method used to rank marker genes: "avg_log2FC" (default), "p_val_adj",
#'   "pct_diff", "Score", "logfc_pval" (avg_log2FC * -log10(p_val_adj)), "rank_product"
#'   (mean rank of avg_log2FC, p_val_adj and pct_diff), "specificity" (avg_log2FC
#'   down-weighted for genes that mark many clusters) or "auc" (needs an AUC column,
#'   e.g. from presto::wilcoxauc).
#' @param ascending Logical value indicating sort direction. If NULL (default), uses method-specific default.
#' @param marker_filters Filters applied before ranking: a named list with any of
#'   \code{max_p_val_adj} (default 0.05), \code{min_log2fc} (default 0.25) and
#'   \code{min_pct} (default 0.1). Use NA to switch one filter off, or FALSE to rank
#'   all genes. Default NULL keeps the defaults.
#' @param marker_layers For layered marker tables (from \code{compute_subcluster_marker_sets},
#'   \code{compute_hierarchical_marker_sets} or their Seurat versions): which layers to use,
#'   in order. Any of "target_vs_background" (lineage), "local" (subtype) and
#'   "global_relabel". Default NULL uses every layer present.
#' @param include_parent_name Logical. For layered marker tables, also name each
#'   subcluster's parent population in the prompt. Default FALSE: use only with trusted,
#'   broad parent labels, since a wrong or overly specific parent name pulls subclusters
#'   toward it.
#' @param reasoning Reasoning effort level: "high", "medium", or "low". Default: NULL (no extended reasoning)
#' @param validate_api_key_before_start Logical. If TRUE (default), validates the API key before starting
#'   batch processing. This prevents confusing error messages when the key is invalid.
#'   Set to FALSE for custom HTTP endpoints or to skip validation.
#' @param proxy Proxy preset for regions where US API providers are blocked. Set to "china" to route through Cloudflare proxy. Default: NULL (direct connection).
#'
#' @return None. This function creates output files and prints execution time.
#' @export
runCASSIA_batch <- function(marker, output_name = "cell_type_analysis_results.json",
                          model = "openai/gpt-6.1-terra", temperature = 0, tissue = "lung",
                          species = "human", additional_info = NULL,
                          celltype_column = NULL, gene_column_name = NULL,
                          max_workers = 10, provider = "openrouter", n_genes = 50,
                          max_retries = 1, validator_involvement = "v1",
                          ranking_method = "avg_log2FC", ascending = NULL, reasoning = NULL,
                          validate_api_key_before_start = TRUE, proxy = NULL,
                          marker_filters = NULL, marker_layers = NULL,
                          include_parent_name = FALSE) {
  .require_python("runCASSIA_batch")

  execution_time <- system.time({
    # Convert R dataframe to Python if df_input is a dataframe
if (is.data.frame(marker)) {
  # Determine the cluster column to check
  cluster_col <- if (!is.null(celltype_column)) celltype_column else "cluster"

  # If the cluster column exists and is a factor, convert it to character
  if (cluster_col %in% names(marker) && is.factor(marker[[cluster_col]])) {
    marker[[cluster_col]] <- as.character(marker[[cluster_col]])
  }
  pd <- reticulate::import("pandas")
  # Direct conversion with convert=TRUE
  marker <- reticulate::r_to_py(marker, convert = TRUE)
} else if (!is.character(marker)) {
  stop("marker must be either a data frame or a character vector")
}
    
    py_cassia$runCASSIA_batch(
      marker = marker,  # Changed parameter name to match Python function
      output_name = output_name,
      model = model,
      temperature = temperature,
      tissue = tissue,
      species = species,
      additional_info = additional_info,
      celltype_column = celltype_column,
      gene_column_name = gene_column_name,
      max_workers = as.integer(max_workers),
      provider = provider,
      n_genes = as.integer(n_genes),
      max_retries = as.integer(max_retries),
      validator_involvement = validator_involvement,
      ranking_method = ranking_method,
      ascending = ascending,
      marker_filters = .cassia_marker_filters(marker_filters),
      marker_layers = if (is.null(marker_layers)) NULL else as.list(marker_layers),
      include_parent_name = isTRUE(include_parent_name),
      reasoning = reasoning,
      validate_api_key_before_start = validate_api_key_before_start,
      proxy = proxy
    )
  })

  print(paste("Execution time for runCASSIA_batch:"))
  print(execution_time)
}





#' Run Batch Analysis Multiple Times
#'
#' @param n Number of times to run the batch analysis.
#' @param marker Path to the CSV file containing marker data.
#' @param output_name Prefix for output JSON files.
#' @param model Character string specifying the model to use.
#' @param temperature Numeric value for temperature parameter.
#' @param tissue Character string specifying the tissue type.
#' @param species Character string specifying the species.
#' @param additional_info Additional information as a character string.
#' @param celltype_column Name of the column containing cell types.
#' @param gene_column_name Name of the column containing gene names.
#' @param max_workers Maximum number of workers for parallel processing.
#' @param batch_max_workers Maximum number of workers for batch processing.
#' @param provider AI provider to use ('openai', 'anthropic', or 'openrouter')
#' @param max_retries Maximum number of retries for failed analyses (default: 1)
#' @param validator_involvement Validator involvement level: "v0" for high involvement (stronger validation), "v1" for moderate involvement (default: "v1")
#'
#' @return None. This function creates output files and prints execution time.
#' @export
runCASSIA_batch_n_times <- function(n, marker, output_name = "cell_type_analysis_results",
                                  model = "openai/gpt-6.1-terra", temperature = 0.3, tissue = "lung",
                                  species = "human", additional_info = NULL,
                                  celltype_column = NULL, gene_column_name = NULL,
                                  max_workers = 10, batch_max_workers = 5,
                                  provider = "openrouter", max_retries = 1, validator_involvement = "v1") {
  if (is.data.frame(marker)) {
    # Determine the cluster column to check
    cluster_col <- if (!is.null(celltype_column)) celltype_column else "cluster"

    # If the cluster column exists and is a factor, convert it to character
    if (cluster_col %in% names(marker) && is.factor(marker[[cluster_col]])) {
      marker[[cluster_col]] <- as.character(marker[[cluster_col]])
    }
    pd <- reticulate::import("pandas")
    # Direct conversion with convert=TRUE
    marker <- reticulate::r_to_py(marker, convert = TRUE)
  } else if (!is.character(marker)) {
    stop("marker must be either a data frame or a character vector")
  }

  execution_time <- system.time({
    tryCatch({
      py_cassia$runCASSIA_batch_n_times(
        as.integer(n), marker, output_name, model, temperature, tissue, 
        species, additional_info, celltype_column, gene_column_name, 
        as.integer(max_workers), as.integer(batch_max_workers), provider,
        as.integer(max_retries), validator_involvement
      )
    }, error = function(e) {
      stop(paste("Error in runCASSIA_batch_n_times:", e$message))
    })
  })
  
  print(paste("Execution time for runCASSIA_batch_n_times:"))
  print(execution_time)
}




#' Process and Save Batch Results
#'
#' @param marker Path to the marker file.
#' @param file_pattern Pattern to match result files.
#' @param output_name Name of the output CSV file.
#' @param celltype_column Name of the column containing cell types.
#' @param max_workers Maximum number of workers for parallel processing.
#' @param model Model to use for processing (default: "openai/gpt-6.1-terra")
#' @param temperature Sampling temperature (0-1).
#' @param provider AI provider to use ('openai', 'anthropic', or 'openrouter')
#' @param main_weight Weight for the main cell type.
#' @param sub_weight Weight for the sub cell type.
#' @param generate_report Logical. Whether to generate an HTML report (default: TRUE)
#' @param report_output_path Character string. Path to save the HTML report (default: 'uq_batch_report.html')
#'
#' @return None. This function processes and saves results to a CSV file and prints execution time.
#' @export
runCASSIA_similarity_score_batch <- function(marker, file_pattern, output_name,
                                               celltype_column = NULL, max_workers = 10, model = "openai/gpt-6.1-terra", temperature = 0, provider = "openrouter", main_weight=0.5, sub_weight=0.5, generate_report = TRUE, report_output_path = NULL) {
  if (is.data.frame(marker)) {
    # Determine the cluster column to check
    cluster_col <- if (!is.null(celltype_column)) celltype_column else "cluster"

    # If the cluster column exists and is a factor, convert it to character
    if (cluster_col %in% names(marker) && is.factor(marker[[cluster_col]])) {
      marker[[cluster_col]] <- as.character(marker[[cluster_col]])
    }
    pd <- reticulate::import("pandas")
    # Direct conversion with convert=TRUE
    marker <- reticulate::r_to_py(marker, convert = TRUE)
  } else if (!is.character(marker)) {
    stop("marker must be either a data frame or a character vector")
  }

  execution_time <- system.time({
    tryCatch({
      py_cassia$runCASSIA_similarity_score_batch(
        marker = marker,
        file_pattern = file_pattern,
        output_name = output_name,
        celltype_column = celltype_column,
        max_workers = as.integer(max_workers),
        model = model,
        temperature = as.numeric(temperature),
        provider = provider,
        main_weight = main_weight,
        sub_weight = sub_weight,
        generate_report = generate_report,
        report_output_path = report_output_path
      )
    }, error = function(e) {
      stop(paste("Error in runCASSIA_similarity_score_batch:", e$message))
    })
  })

  print(paste("Execution time for runCASSIA_batch_get_similarity_score:"))
  print(execution_time)
}







#' Generate Cell Type Analysis Report
#'
#' @param full_result_path Path to the full results CSV file
#' @param marker Path to the marker genes CSV file or data frame with marker data
#' @param cluster_name Name of the cluster to analyze, or a vector of cluster names
#'   (e.g. `c("3", "7", "12")`). With several clusters, each is boosted in parallel
#'   (up to `max_workers` at once) and gets its own reports named
#'   `{output_name}_{cluster}`, plus a `{output_name}_boost_summary.csv` table.
#'   Leave it `NULL` and set `score_threshold` to boost every low-scoring cluster.
#' @param major_cluster_info General information about the dataset (e.g., "Human PBMC")
#' @param output_name Name of the output HTML file
#' @param num_iterations Number of iterations for marker analysis (default=5)
#' @param model Model to use for analysis (default="anthropic/claude-sonnet-5.6")
#' @param provider AI provider to use ('openai', 'anthropic', or 'openrouter')
#' @param temperature Sampling temperature (0-1)
#' @param conversation_history_mode Mode for extracting conversation history ("full", "final", or "none") (default: "full")
#' @param search_strategy Search strategy - "breadth" (test multiple hypotheses) or "depth" (one hypothesis at a time) (default: "breadth")
#' @param report_style Style of report ("per_iteration" or "total_summary") (default: "per_iteration")
#' @param conversations_json_path Path to the conversations JSON file, or "auto" to auto-detect from full_result_path (default: "auto")
#' @param species Species for the analysis (default: "human")
#' @param auto_convert_ids Logical. Whether to auto-convert gene IDs (default: TRUE)
#' @param reasoning Reasoning effort level: "high", "medium", or "low" (default: NULL, no extended reasoning)
#' @param max_workers Maximum clusters boosted at the same time when `cluster_name` has several clusters (default: 4)
#' @param score_threshold Instead of `cluster_name`, boost every cluster whose quality
#'   score is below this value (0-100). Scores are read from `scored_result_path`, else
#'   from a `Score` column in `full_result_path`, else from the matching `{base}_scored.csv`.
#' @param scored_result_path Output CSV of `runCASSIA_score_batch()`, used with `score_threshold` (default: NULL)
#' @param ... Additional arguments passed to the Python function
#'
#' @return Invisibly, a list with the run status and report paths. For several
#'   clusters it holds `status` ("success", "partial" or "error"), `clusters`,
#'   per-cluster `results` and `summary_csv`. Output files are written to disk.
#' @export
runCASSIA_annotationboost <- function(full_result_path,
                                     marker,
                                     cluster_name = NULL,
                                     major_cluster_info,
                                     output_name,
                                     num_iterations = 5,
                                     model = "anthropic/claude-sonnet-5.6",
                                     provider = "openrouter",
                                     temperature = 0.1,
                                     conversation_history_mode = "full",
                                     search_strategy = "breadth",
                                     report_style = "per_iteration",
                                     conversations_json_path = "auto",
                                     species = "human",
                                     auto_convert_ids = TRUE,
                                     reasoning = NULL,
                                     max_workers = 4,
                                     score_threshold = NULL,
                                     scored_result_path = NULL,
                                     ...) {
  if (is.data.frame(marker)) {
    # Factors can cause issues with reticulate, convert to character
    if ("cluster" %in% names(marker) && is.factor(marker[["cluster"]])) {
      marker[["cluster"]] <- as.character(marker[["cluster"]])
    }
    pd <- reticulate::import("pandas")
    # Direct conversion with convert=TRUE
    marker <- reticulate::r_to_py(marker, convert = TRUE)
  } else if (!is.character(marker)) {
    stop("marker must be either a data frame or a character vector")
  }

  # Several clusters -> pass a Python list so all of them are boosted in parallel
  if (is.factor(cluster_name)) cluster_name <- as.character(cluster_name)
  if (length(cluster_name) > 1) cluster_name <- as.list(cluster_name)

  tryCatch({
    result <- py_cassia$runCASSIA_annotationboost(
      full_result_path = full_result_path,
      marker = marker,
      cluster_name = cluster_name,
      major_cluster_info = major_cluster_info,
      output_name = output_name,
      num_iterations = as.integer(num_iterations),
      model = model,
      provider = provider,
      temperature = as.numeric(temperature),
      conversation_history_mode = conversation_history_mode,
      search_strategy = search_strategy,
      report_style = report_style,
      conversations_json_path = conversations_json_path,
      species = species,
      auto_convert_ids = auto_convert_ids,
      reasoning = reasoning,
      max_workers = as.integer(max_workers),
      score_threshold = if (is.null(score_threshold)) NULL else as.numeric(score_threshold),
      scored_result_path = scored_result_path
    )

    invisible(result)

  }, error = function(e) {
    error_msg <- paste("Error in runCASSIA_annotationboost:", e$message)
    stop(error_msg)
  })
}


#' Generate Cell Type Analysis Report with Additional Task
#'
#' @param full_result_path Path to the full results CSV file
#' @param marker Path to the marker genes CSV file or data frame with marker data
#' @param cluster_name Name of the cluster to analyze, or a vector of cluster names
#'   (e.g. `c("3", "7", "12")`). With several clusters, each is boosted in parallel
#'   (up to `max_workers` at once) and gets its own reports named
#'   `{output_name}_{cluster}`, plus a `{output_name}_boost_summary.csv` table.
#'   Leave it `NULL` and set `score_threshold` to boost every low-scoring cluster.
#' @param major_cluster_info General information about the dataset (e.g., "Human PBMC")
#' @param output_name Name of the output HTML file
#' @param num_iterations Number of iterations for marker analysis (default=5)
#' @param model Model to use for analysis (default="anthropic/claude-sonnet-5.6")
#' @param provider AI provider to use ('openai', 'anthropic', or 'openrouter')
#' @param additional_task Additional task to perform during analysis
#' @param temperature Sampling temperature (0-1)
#' @param conversation_history_mode Mode for extracting conversation history ("full", "final", or "none") (default: "full")
#' @param search_strategy Search strategy - "breadth" (test multiple hypotheses) or "depth" (one hypothesis at a time) (default: "breadth")
#' @param report_style Style of report ("per_iteration" or "total_summary") (default: "per_iteration")
#' @param validator_involvement Validator involvement level: "v0" for high involvement (stronger validation), "v1" for moderate involvement (default: "v1")
#' @param conversations_json_path Path to the conversations JSON file, or "auto" to auto-detect from full_result_path (default: "auto")
#' @param max_workers Maximum clusters boosted at the same time when `cluster_name` has several clusters (default: 4)
#' @param score_threshold Instead of `cluster_name`, boost every cluster whose quality
#'   score is below this value (0-100). Scores are read from `scored_result_path`, else
#'   from a `Score` column in `full_result_path`, else from the matching `{base}_scored.csv`.
#' @param scored_result_path Output CSV of `runCASSIA_score_batch()`, used with `score_threshold` (default: NULL)
#' @param ... Additional parameters for future compatibility
#'
#' @return Invisibly, a list with the run status and report paths (see `runCASSIA_annotationboost`).
#' @export
runCASSIA_annotationboost_additional_task <- function(full_result_path,
                                                     marker,
                                                     cluster_name = NULL,
                                                     major_cluster_info,
                                                     output_name,
                                                     num_iterations = 5,
                                                     model = "anthropic/claude-sonnet-5.6",
                                                     provider = "openrouter",
                                                     additional_task = "check if this is a cancer cluster",
                                                     temperature = 0.1,
                                                     conversation_history_mode = "full",
                                                     search_strategy = "breadth",
                                                     report_style = "per_iteration",
                                                     validator_involvement = "v1",
                                                     conversations_json_path = "auto",
                                                     max_workers = 4,
                                                     score_threshold = NULL,
                                                     scored_result_path = NULL,
                                                     ...) {
  if (is.data.frame(marker)) {
    # Factors can cause issues with reticulate, convert to character
    if ("cluster" %in% names(marker) && is.factor(marker[["cluster"]])) {
      marker[["cluster"]] <- as.character(marker[["cluster"]])
    }
    pd <- reticulate::import("pandas")
    # Direct conversion with convert=TRUE
    marker <- reticulate::r_to_py(marker, convert = TRUE)
  } else if (!is.character(marker)) {
    stop("marker must be either a data frame or a character vector")
  }

  if (is.factor(cluster_name)) cluster_name <- as.character(cluster_name)
  if (length(cluster_name) > 1) cluster_name <- as.list(cluster_name)

  tryCatch({
    result <- py_cassia$runCASSIA_annotationboost_additional_task(
      full_result_path = full_result_path,
      marker = marker,
      cluster_name = cluster_name,
      major_cluster_info = major_cluster_info,
      output_name = output_name,
      num_iterations = as.integer(num_iterations),
      model = model,
      provider = provider,
      additional_task = additional_task,
      temperature = as.numeric(temperature),
      conversation_history_mode = conversation_history_mode,
      search_strategy = search_strategy,
      report_style = report_style,
      validator_involvement = validator_involvement,
      conversations_json_path = conversations_json_path,
      max_workers = as.integer(max_workers),
      score_threshold = if (is.null(score_threshold)) NULL else as.numeric(score_threshold),
      scored_result_path = scored_result_path
    )

    invisible(result)

  }, error = function(e) {
    error_msg <- paste("Error in runCASSIA_annotationboost_additional_task:", e$message)
    stop(error_msg)
  })
}


#' Run Scoring with Progress Updates
#'
#' @param input_file Path to input CSV file
#' @param output_file Path to output CSV file (optional)
#' @param max_workers Maximum number of parallel workers
#' @param model Model to use
#' @param temperature Sampling temperature (0-1)
#' @param provider AI provider to use ('openai', 'anthropic', or 'openrouter')
#' @param max_retries Maximum number of retries for failed analyses (default: 1)
#'
#' @return None
#' @export
runCASSIA_score_batch <- function(input_file,
                                    output_file = NULL,
                                    max_workers = 4,
                                    model = "anthropic/claude-sonnet-5.6",
                                    temperature = 0,
                                    provider = "openrouter",
                                    max_retries = 1) {
  .require_python("runCASSIA_score_batch")

  tryCatch({
    results <- py_cassia$runCASSIA_score_batch(
      input_file = input_file,
      output_file = output_file,
      max_workers = as.integer(max_workers),
      model = model,
      temperature = as.numeric(temperature),
      provider = provider,
      max_retries = as.integer(max_retries)
    )

    return(results)

  }, error = function(e) {
    error_msg <- paste("Error in runCASSIA_score_batch:", e$message, "\n",
                      "Python traceback:", reticulate::py_last_error())
    stop(error_msg)
  })
}

#' Generate HTML Reports from Scored Results
#'
#' This function processes a CSV file containing scored annotation results and generates 
#' individual HTML reports for each row, along with an index page.
#'
#' @param csv_path Character string. Path to the CSV file containing scored results.
#' @param output_name Character string. Base name for the output index file (default: "CASSIA_reports_summary").
#'
#' @details 
#' The function generates:
#' 1. Individual HTML reports for each annotation result
#' 2. An index page linking to all generated reports
#' 
#' The CSV file should contain columns:
#' - Conversation History
#' - Scoring_Reasoning
#' - Score
#'
#' @return None. Files are written to the current directory.
#' @export
#'
#' @examples
#' \dontrun{
#' runCASSIA_generate_score_report("path/to/scored_results.csv")
#' }
runCASSIA_generate_score_report <- function(csv_path, output_name = "CASSIA_reports_summary") {
  tryCatch({
    py_cassia$runCASSIA_generate_score_report(
      csv_path = csv_path,
      index_name = output_name
    )
    message("Reports generated successfully. Check the current directory for the generated HTML files.")
  }, error = function(e) {
    error_msg <- paste("Error in generating reports:", e$message, "\n",
                      "Python traceback:", reticulate::py_last_error())
    stop(error_msg)
  })
}


#' Run Complete Cell Analysis Pipeline
#'
#' @param output_file_name Base name for output files
#' @param tissue Tissue type being analyzed
#' @param species Species being analyzed
#' @param marker Marker data (data frame or file path)
#' @param max_workers Maximum number of concurrent workers (default: 4)
#' @param overall_provider Main provider for all pipeline stages. One of "openai",
#'   "anthropic", or "openrouter". Sets default models for all stages.
#'   Individual model parameters can override specific stages. (default: "openrouter")
#' @param annotation_model Override annotation model. If NULL, uses overall_provider's default.
#' @param annotation_provider Override provider for annotation only.
#' @param score_model Override scoring model. If NULL, uses overall_provider's default.
#' @param score_provider Override provider for scoring only.
#' @param annotationboost_model Override boost model. If NULL, uses overall_provider's default.
#' @param annotationboost_provider Override provider for boost only.
#' @param score_threshold Threshold for identifying low-scoring clusters (default: 75)
#' @param additional_info Additional information for analysis (default: NULL)
#' @param max_retries Maximum number of retries for failed analyses (default: 1)
#' @param do_merge_annotations Whether to run the merging annotations step (default: TRUE)
#' @param merge_model Override merge model. If NULL, uses overall_provider's default.
#' @param merge_provider Override provider for merging only.
#' @param conversation_history_mode Mode for extracting conversation history ("full", "final", or "none") (default: "final")
#' @param search_strategy Search strategy for annotation boost - "breadth" (test multiple hypotheses) or "depth" (one hypothesis at a time) (default: "breadth")
#' @param report_style Style of report for annotation boost ("per_iteration" or "total_summary") (default: "per_iteration")
#' @param ranking_method Method to rank genes ('avg_log2FC', 'p_val_adj', 'pct_diff', 'Score',
#'   'logfc_pval', 'rank_product', 'specificity', 'auc'); see \code{runCASSIA_batch} (default: "avg_log2FC")
#' @param ascending Sort direction (NULL uses default for each method) (default: NULL)
#' @param marker_filters Filters applied before ranking; see \code{runCASSIA_batch} (default: NULL)
#' @param validator_involvement Validator involvement level: "v0" for high involvement (stronger validation), "v1" for moderate involvement (default: "v1")
#' @param output_dir Directory where the output folder will be created. If NULL, uses current working directory. (default: NULL)
#' @param validate_api_keys_before_start Logical. If TRUE (default), validates the API key before starting.
#'   Fails fast with clear error message if the key is invalid.
#' @param n_genes Number of top genes to extract per cluster for annotation (default: 50)
#'
#' @return None. Creates output files and generates reports.
#' @export
runCASSIA_pipeline <- function(
    output_file_name,
    tissue,
    species,
    marker,
    max_workers = 4,
    overall_provider = "openrouter",
    annotation_model = NULL,
    annotation_provider = NULL,
    score_model = NULL,
    score_provider = NULL,
    annotationboost_model = NULL,
    annotationboost_provider = NULL,
    score_threshold = 75,
    additional_info = NULL,
    max_retries = 1,
    do_merge_annotations = TRUE,
    merge_model = NULL,
    merge_provider = NULL,
    conversation_history_mode = "final",
    search_strategy = "breadth",
    report_style = "per_iteration",
    ranking_method = "avg_log2FC",
    ascending = NULL,
    validator_involvement = "v1",
    output_dir = NULL,
    validate_api_keys_before_start = TRUE,
    n_genes = 50L,
    marker_filters = NULL
) {
  .require_python("runCASSIA_pipeline")

  # Convert R dataframe to Python if marker is a dataframe
  if (is.data.frame(marker)) {
    # Determine the cluster column to check
    cluster_col <- "cluster"
    if ("cluster" %in% names(marker)) {
      cluster_col <- "cluster"
    } else if (length(names(marker)) > 0) {
      cluster_col <- names(marker)[1]  # Use first column if no cluster column
    }

    # If the cluster column exists and is a factor, convert it to character
    if (cluster_col %in% names(marker) && is.factor(marker[[cluster_col]])) {
      marker[[cluster_col]] <- as.character(marker[[cluster_col]])
    }
    pd <- reticulate::import("pandas")
    # Direct conversion with convert=TRUE
    marker <- reticulate::r_to_py(marker, convert = TRUE)
  } else if (!is.character(marker)) {
    stop("marker must be either a data frame or a character vector")
  }

  tryCatch({
    py_cassia$runCASSIA_pipeline(
      output_file_name = output_file_name,
      tissue = tissue,
      species = species,
      marker = marker,
      max_workers = as.integer(max_workers),
      overall_provider = overall_provider,
      annotation_model = annotation_model,
      annotation_provider = annotation_provider,
      score_model = score_model,
      score_provider = score_provider,
      annotationboost_model = annotationboost_model,
      annotationboost_provider = annotationboost_provider,
      score_threshold = as.numeric(score_threshold),
      additional_info = if (is.null(additional_info)) "None" else additional_info,
      max_retries = as.integer(max_retries),
      merge_annotations = do_merge_annotations,
      merge_model = merge_model,
      merge_provider = merge_provider,
      conversation_history_mode = conversation_history_mode,
      ranking_method = ranking_method,
      ascending = ascending,
      marker_filters = .cassia_marker_filters(marker_filters),
      report_style = report_style,
      validator_involvement = validator_involvement,
      output_dir = output_dir,
      validate_api_keys_before_start = validate_api_keys_before_start,
      n_genes = as.integer(n_genes),
      search_strategy = search_strategy
    )
    
    invisible(NULL)
    
  }, error = function(e) {
    error_msg <- paste("Error in runCASSIA_pipeline:", e$message)
    if (!is.null(reticulate::py_last_error())) {
      error_msg <- paste(error_msg, "\nPython traceback:", reticulate::py_last_error())
    }
    stop(error_msg)
  })
}



#' Compare Cell Types Using Different Models
#'
#' @param tissue Character string specifying the tissue type
#' @param celltypes Character vector of 2-4 cell types to compare
#' @param marker Character vector or string of marker genes
#' @param species Character string specifying the species (default: "human")
#' @param model_list Character vector of model names to use (optional)
#' @param output_file Character string specifying output file path (optional)
#'
#' @return A list containing responses from different models
#' @export
compareCelltypes <- function(tissue, celltypes, marker, species = "human", model_list = NULL, output_file = NULL) {
  tryCatch({
    # Input validation
    if (length(celltypes) < 2 || length(celltypes) > 5) {
      stop("Please provide 2-5 cell types to compare")
    }
    
    # Convert marker_set to string if it's a vector
    if (is.vector(marker)) {
      marker <- paste(marker, collapse = ", ")
    }
    
    # Call the Python function
    responses <- py_cassia$compareCelltypes(
      tissue = tissue,
      celltypes = celltypes,
      marker_set = marker,
      species = species,
      model_list = model_list,
      output_file = output_file
    )

  }, error = function(e) {
    error_msg <- paste("Error in compareCelltypes:", e$message, "\n",
                      "Python traceback:", reticulate::py_last_error())
    stop(error_msg)
  })
}


#' Symphony Compare - Advanced Multi-Model Cell Type Comparison with Consensus Building
#'
#' Orchestrate multiple AI models to compare cell types with automatic consensus building.
#' This function conducts a comprehensive cell type comparison using multiple AI models in parallel,
#' automatically triggering discussion rounds when models disagree on the best matching cell type.
#' Think of it as a virtual panel of expert biologists debating and reaching consensus.
#'
#' @param tissue Character string specifying the tissue type (e.g., "blood", "brain", "liver")
#' @param celltypes Character vector of 2-4 cell types to compare
#' @param marker_set Character vector or string of gene markers to analyze
#' @param species Character string specifying the species (default: "human")
#' @param model_preset Character string specifying preset model configuration. Options:
#'   \itemize{
#'     \item "budget": Cost-effective models (default)
#'     \item "premium": High-performance ensemble (Gemini 4 Carbon, Claude Opus 5.6, GPT-6.3 Astra, Grok 4.7)
#'     \item "custom": Use custom_models list
#'   }
#' @param custom_models Character vector of custom models to use (when model_preset="custom")
#' @param output_dir Character string specifying directory to save results (default: current directory)
#' @param output_basename Character string for base name of output files (auto-generated if NULL)
#' @param enable_discussion Logical indicating whether to enable automatic discussion rounds when no consensus (default: TRUE)
#' @param max_discussion_rounds Integer specifying maximum discussion rounds to perform (default: 2)
#' @param consensus_threshold Numeric value (0-1) specifying fraction of models that must agree for consensus (default: 0.8)
#' @param generate_report Logical indicating whether to generate interactive HTML report (default: TRUE)
#' @param api_key Character string for OpenRouter API key (uses environment variable if NULL)
#' @param verbose Logical indicating whether to print progress messages (default: TRUE)
#'
#' @return A list containing:
#'   \itemize{
#'     \item results: List of all model responses and scores
#'     \item consensus: The consensus cell type (if reached)
#'     \item confidence: Confidence level of the consensus (0-1)
#'     \item csv_file: Path to the generated CSV file
#'     \item html_file: Path to the generated HTML report (if enabled)
#'     \item summary: Summary statistics of the comparison
#'     \item dataframe: R data frame with structured results
#'   }
#'
#' @examples
#' \dontrun{
#' # Basic usage - let Symphony Compare handle everything
#' results <- symphonyCompare(
#'   tissue = "peripheral blood",
#'   celltypes = c("T cell", "B cell", "NK cell", "Monocyte"),
#'   marker_set = c("CD3", "CD4", "CD8", "CD19", "CD20", "CD16", "CD56", "CD14"),
#'   species = "human"
#' )
#' 
#' # Access the results
#' cat("Consensus:", results$consensus, "\n")
#' cat("Confidence:", sprintf("%.1f%%", results$confidence * 100), "\n")
#' 
#' # Advanced usage with custom settings
#' results <- symphonyCompare(
#'   tissue = "brain",
#'   celltypes = c("Neuron", "Astrocyte", "Microglia", "Oligodendrocyte"),
#'   marker_set = c("RBFOX3", "GFAP", "IBA1", "OLIG2", "MAP2", "S100B", "CD11B", "MBP"),
#'   species = "mouse",
#'   model_preset = "premium",  # Use the high-performance ensemble
#'   enable_discussion = TRUE,  # Enable automatic discussion rounds
#'   max_discussion_rounds = 3,  # Allow up to 3 discussion rounds
#'   consensus_threshold = 0.75,  # 75% of models must agree
#'   output_dir = "./symphony_results",
#'   verbose = TRUE
#' )
#' }
#'
#' @export
symphonyCompare <- function(tissue, celltypes, marker_set, species = "human", 
                          model_preset = "budget", custom_models = NULL,
                          output_dir = NULL, output_basename = NULL,
                          enable_discussion = TRUE, max_discussion_rounds = 2L,
                          consensus_threshold = 0.8, generate_report = TRUE,
                          api_key = NULL, verbose = TRUE) {
  tryCatch({
    # Input validation
    if (length(celltypes) < 2 || length(celltypes) > 4) {
      stop("Please provide 2-4 cell types to compare")
    }
    
    # Convert marker_set to string if it's a vector
    if (is.vector(marker_set)) {
      marker_set <- paste(marker_set, collapse = ", ")
    }
    
    # Convert R types to Python-compatible types
    max_discussion_rounds <- as.integer(max_discussion_rounds)
    consensus_threshold <- as.numeric(consensus_threshold)
    enable_discussion <- as.logical(enable_discussion)
    generate_report <- as.logical(generate_report)
    verbose <- as.logical(verbose)
    
    # Call the Python function
    results <- py_cassia$symphonyCompare(
      tissue = tissue,
      celltypes = celltypes,
      marker_set = marker_set,
      species = species,
      model_preset = model_preset,
      custom_models = custom_models,
      output_dir = output_dir,
      output_basename = output_basename,
      enable_discussion = enable_discussion,
      max_discussion_rounds = max_discussion_rounds,
      consensus_threshold = consensus_threshold,
      generate_report = generate_report,
      api_key = api_key,
      verbose = verbose
    )
    
    # Convert Python dataframe to R dataframe if it exists
    if (!is.null(results$dataframe)) {
      results$dataframe <- reticulate::py_to_r(results$dataframe)
    }
    
    # Return the results
    return(results)
    
  }, error = function(e) {
    error_msg <- paste("Error in symphonyCompare:", e$message, "\n",
                      "Python traceback:", reticulate::py_last_error())
    stop(error_msg)
  })
}






#' Compute Subcluster Marker Sets
#'
#' Compute three complementary marker views for a parent-cluster subclustering
#' workflow: local sibling comparison, global relabel comparison, and target
#' subcluster versus cells outside the parent cluster.
#'
#' @param data A Seurat object, an AnnData object from reticulate, or a path to a .h5ad file.
#'   Seurat objects are handled in R with \code{Seurat::FindMarkers} (see
#'   \code{compute_subcluster_marker_sets_seurat}).
#' @param parent_col Observation column containing broad parent labels.
#' @param parent_label Parent population to analyze.
#' @param subcluster_col Observation column containing subcluster IDs.
#' @param modes Character vector of marker modes. Defaults to all three modes:
#'   "local", "global_relabel", and "target_vs_background".
#' @param n_genes Number of ranked marker genes per subcluster per mode.
#' @param method Scanpy rank_genes_groups method, e.g. "wilcoxon" or "t-test".
#' @param output_dir Optional directory where CSV files and metadata JSON are written.
#' @param use_raw Whether to use adata.raw. Optional.
#' @param layer Optional AnnData layer name.
#' @param rankby_abs Whether to rank by absolute scores.
#' @param tie_correct Whether to use tie correction for Scanpy's Wilcoxon test.
#' @param expression_threshold Expression threshold for pct.1/pct.2 calculation.
#' @param min_log2fc Optional minimum avg_log2FC filter.
#' @param max_p_val_adj Maximum adjusted p-value kept (default: 0.05; NULL for none).
#' @param rank_by Gene ordering after filtering: "avg_log2FC" (default),
#'   "logfc_pval", "p_val_adj", "pct_diff", or "score" (scanpy's own order; AnnData only).
#' @param min_pct Minimum fraction of target cells expressing the gene (default: 0.1).
#'
#' @return A Python dictionary converted by reticulate. It contains marker
#'   DataFrames for each mode plus a combined marker table.
#' @export
compute_subcluster_marker_sets <- function(data,
                                           parent_col,
                                           parent_label,
                                           subcluster_col,
                                           modes = c("local", "global_relabel", "target_vs_background"),
                                           n_genes = 50L,
                                           method = "wilcoxon",
                                           output_dir = NULL,
                                           use_raw = NULL,
                                           layer = NULL,
                                           rankby_abs = FALSE,
                                           tie_correct = FALSE,
                                           expression_threshold = 0,
                                           min_log2fc = 0.25,
                                           max_p_val_adj = 0.05,
                                           rank_by = "avg_log2FC",
                                           min_pct = 0.1) {
  if (inherits(data, "Seurat")) {
    return(compute_subcluster_marker_sets_seurat(
      data, parent_col = parent_col, parent_label = parent_label,
      subcluster_col = subcluster_col, modes = modes, n_genes = n_genes,
      test_use = .scanpy_to_seurat_test(method), min_log2fc = min_log2fc,
      max_p_val_adj = max_p_val_adj, rank_by = rank_by, min_pct = min_pct,
      output_dir = output_dir
    ))
  }
  py_cassia$compute_subcluster_marker_sets(
    data = data,
    parent_col = parent_col,
    parent_label = parent_label,
    subcluster_col = subcluster_col,
    modes = modes,
    n_genes = as.integer(n_genes),
    method = method,
    output_dir = output_dir,
    use_raw = use_raw,
    layer = layer,
    rankby_abs = rankby_abs,
    tie_correct = tie_correct,
    expression_threshold = as.numeric(expression_threshold),
    min_log2fc = min_log2fc,
    max_p_val_adj = max_p_val_adj,
    rank_by = rank_by,
    min_pct = min_pct
  )
}


#' Process Subclusters
#'
#' @param marker Marker data (data frame or file path)
#' @param major_cluster_info Description of the major cluster type
#' @param output_name Base name for the output file (will add .csv if not present)
#' @param model Model name for the selected provider (default: "anthropic/claude-sonnet-5.6")
#' @param temperature Temperature parameter for API calls (default: 0)
#' @param provider AI provider to use (default: "anthropic")
#' @param n_genes Number of top genes to use (default: 50)
#' @param tissue Tissue type being analyzed (e.g., "lung", "brain"). Optional (default: NULL)
#' @param species Species being analyzed (e.g., "human", "mouse"). Optional (default: NULL)
#' @param additional_context Optional additional context string (e.g., tissue type, experimental conditions)
#' @param use_reference Logical. Whether to retrieve subtype references before subcluster annotation (default: FALSE)
#' @param reference_provider Provider for reference selection (default: same as provider)
#' @param reference_model Model for reference selection
#' @param reference_cell_type_hint Optional parent lineage hint, e.g. "macrophage"
#' @param reference_depth Reference extraction depth, "detailed" or "summary"
#' @param reference_max_content_length Maximum characters extracted per reference result
#' @param reference_max_context_length Maximum total reference context characters
#'
#' @return None. This function processes subclusters and saves results to a CSV file.
#' @export
runCASSIA_subclusters <- function(marker, major_cluster_info, output_name,
                               model = "anthropic/claude-sonnet-5.6", temperature = 0,
                               provider = "openrouter", n_genes = 50L,
                               tissue = NULL, species = NULL,
                               additional_context = NULL,
                               use_reference = FALSE,
                               reference_provider = NULL,
                               reference_model = NULL,
                               reference_cell_type_hint = NULL,
                               reference_depth = "detailed",
                               reference_max_content_length = 5000L,
                               reference_max_context_length = 12000L) {
  py_cassia$runCASSIA_subclusters(
    marker = marker,
    major_cluster_info = major_cluster_info,
    output_name = output_name,
    model = model,
    temperature = as.numeric(temperature),
    provider = provider,
    n_genes = as.integer(n_genes),
    tissue = tissue,
    species = species,
    additional_context = additional_context,
    use_reference = use_reference,
    reference_provider = reference_provider,
    reference_model = reference_model,
    reference_cell_type_hint = reference_cell_type_hint,
    reference_depth = reference_depth,
    reference_max_content_length = as.integer(reference_max_content_length),
    reference_max_context_length = as.integer(reference_max_context_length)
  )
}

#' Run Analysis Multiple Times for Subclusters
#'
#' @param n Number of times to run the analysis
#' @param marker Marker data (data frame or file path)
#' @param major_cluster_info Description of the major cluster type
#' @param base_output_name Base name for output CSV files
#' @param model Model name for the selected provider (default: "anthropic/claude-sonnet-5.6")
#' @param temperature Temperature parameter for API calls (default: 0)
#' @param provider AI provider to use (default: "anthropic")
#' @param max_workers Maximum number of workers for parallel processing (default: 5)
#' @param n_genes Number of top genes to use (default: 50)
#' @param tissue Tissue type being analyzed (e.g., "lung", "brain"). Optional (default: NULL)
#' @param species Species being analyzed (e.g., "human", "mouse"). Optional (default: NULL)
#' @param additional_context Optional additional context string (e.g., tissue type, experimental conditions)
#' @param use_reference Logical. Whether to retrieve subtype references before subcluster annotation (default: FALSE)
#' @param reference_provider Provider for reference selection (default: same as provider)
#' @param reference_model Model for reference selection
#' @param reference_cell_type_hint Optional parent lineage hint, e.g. "macrophage"
#' @param reference_depth Reference extraction depth, "detailed" or "summary"
#' @param reference_max_content_length Maximum characters extracted per reference result
#' @param reference_max_context_length Maximum total reference context characters
#'
#' @return None. This function runs the analysis multiple times and saves results to CSV files.
#' @export
runCASSIA_n_subcluster <- function(n, marker, major_cluster_info, base_output_name,
                                               model = "anthropic/claude-sonnet-5.6", temperature = 0.3,
                                               provider = "openrouter", max_workers = 5, n_genes = 50L,
                                               tissue = NULL, species = NULL,
                                               additional_context = NULL,
                                               use_reference = FALSE,
                                               reference_provider = NULL,
                                               reference_model = NULL,
                                               reference_cell_type_hint = NULL,
                                               reference_depth = "detailed",
                                               reference_max_content_length = 5000L,
                                               reference_max_context_length = 12000L) {
  py_cassia$runCASSIA_n_subcluster(
    n = as.integer(n),
    marker = marker,
    major_cluster_info = major_cluster_info,
    base_output_name = base_output_name,
    model = model,
    temperature = temperature,
    provider = provider,
    max_workers = as.integer(max_workers),
    n_genes = as.integer(n_genes),
    tissue = tissue,
    species = species,
    additional_context = additional_context,
    use_reference = use_reference,
    reference_provider = reference_provider,
    reference_model = reference_model,
    reference_cell_type_hint = reference_cell_type_hint,
    reference_depth = reference_depth,
    reference_max_content_length = as.integer(reference_max_content_length),
    reference_max_context_length = as.integer(reference_max_context_length)
  )
}

#' Generate Subclustering HTML Report
#' 
#' Generate a beautiful HTML report for subclustering batch results, showing annotation, 
#' reasoning, and top markers in an interactive format.
#' 
#' @param csv_path Character string specifying the path to the subclustering CSV results file
#' @param html_report_path Character string specifying the output path for the HTML report. 
#'   If NULL, will use the same name as csv_path but with .html extension
#' @param model_name Character string specifying the model name to display in the report. 
#'   If NULL, will extract from the CSV filename
#' 
#' @return None. This function generates an HTML report file.
#' 
#' @examples
#' \dontrun{
#' # Generate a subclustering report from CSV results
#' generate_subclustering_report(
#'   csv_path = "subclustering_results.csv",
#'   html_report_path = "subclustering_report.html",
#'   model_name = "Gemini-2.5-Flash"
#' )
#' 
#' # Auto-generate HTML filename and model name
#' generate_subclustering_report("subclustering_results.csv")
#' }
#' 
#' @export
generate_subclustering_report <- function(csv_path, html_report_path = NULL, model_name = NULL) {
  tryCatch({
    py_cassia$generate_subclustering_report(
      csv_path = csv_path,
      html_report_path = html_report_path,
      model_name = model_name
    )
  }, error = function(e) {
    error_msg <- paste("Error in generate_subclustering_report:", e$message, "\n",
                      "Python traceback:", reticulate::py_last_error())
    stop(error_msg)
  })
}

#' Generate HTML Evaluation Report
#' 
#' Generate a comprehensive HTML report for evaluation results with visualizations,
#' metrics, and sample analyses.
#' 
#' @param result_df Data frame containing the evaluation results
#' @param gold_col Character string specifying the column name for ground truth/gold standard values
#' @param pred_col Character string specifying the column name for predicted values
#' @param score_col Character string specifying the column name for evaluation scores (default: "score")
#' @param reasoning_col Character string specifying the column name for reasoning/explanation text (default: "reasoning")
#' @param metrics Named list of pre-calculated metrics (optional, will be calculated if NULL)
#' @param html_report_path Character string specifying the output path for HTML report (default: "report.html")
#' @param model_name Character string specifying the model name to display in the report (optional)
#' 
#' @return None. This function generates an HTML report file.
#' 
#' @examples
#' \dontrun{
#' # Generate evaluation report
#' generate_html_report(
#'   result_df = evaluation_results,
#'   gold_col = "Cluster ID",
#'   pred_col = "Predicted General Cell Type",
#'   score_col = "evaluation_score",
#'   reasoning_col = "explanation",
#'   html_report_path = "evaluation_report.html",
#'   model_name = "Claude-3.5-Sonnet"
#' )
#' }
#' 
#' @export
generate_html_report <- function(result_df, gold_col, pred_col, score_col = "score", 
                                reasoning_col = "reasoning", metrics = NULL, 
                                html_report_path = "report.html", model_name = NULL) {
  tryCatch({
    py_cassia$generate_html_report(
      result_df = result_df,
      gold_col = gold_col,
      pred_col = pred_col,
      score_col = score_col,
      reasoning_col = reasoning_col,
      metrics = metrics,
      html_report_path = html_report_path,
      model_name = model_name
    )
  }, error = function(e) {
    error_msg <- paste("Error in generate_html_report:", e$message, "\n",
                      "Python traceback:", reticulate::py_last_error())
    stop(error_msg)
  })
}

#' Calculate Evaluation Metrics
#' 
#' Calculate comprehensive metrics from evaluation results including mean scores,
#' distributions, and performance ratios.
#' 
#' @param eval_df Data frame containing evaluation results
#' @param score_col Character string specifying the column name for evaluation scores (default: "score")
#' 
#' @return A named list containing calculated metrics:
#'   \itemize{
#'     \item mean_score: Average score
#'     \item median_score: Median score  
#'     \item min_score: Minimum score
#'     \item max_score: Maximum score
#'     \item std_score: Standard deviation of scores
#'     \item count: Number of evaluations
#'     \item For 0-5 scale: perfect_ratio, very_good_ratio, good_ratio, partial_ratio, poor_ratio, nonsensical_ratio
#'   }
#' 
#' @examples
#' \dontrun{
#' # Calculate metrics from evaluation results
#' metrics <- calculate_evaluation_metrics(
#'   eval_df = evaluation_results,
#'   score_col = "evaluation_score"
#' )
#' 
#' # Print key metrics
#' cat("Mean Score:", metrics$mean_score, "\n")
#' cat("Perfect Predictions:", sprintf("%.1f%%", metrics$perfect_ratio * 100), "\n")
#' }
#' 
#' @export
calculate_evaluation_metrics <- function(eval_df, score_col = "score") {
  tryCatch({
    result <- py_cassia$calculate_evaluation_metrics(
      eval_df = eval_df,
      score_col = score_col
    )
    # Convert Python dict to R list
    return(reticulate::py_to_r(result))
  }, error = function(e) {
    error_msg <- paste("Error in calculate_evaluation_metrics:", e$message, "\n",
                      "Python traceback:", reticulate::py_last_error())
    stop(error_msg)
  })
}

# =============================================================================
# Merging Annotation Functions
# =============================================================================

#' Merge Cell Cluster Annotations
#'
#' Agent function that reads a CSV file with cell cluster annotations and merges/groups them
#' using an LLM to suggest biologically meaningful groupings.
#'
#' @param csv_path Path to the CSV file containing cluster annotations
#' @param output_path Path to save the results (if NULL, returns DataFrame without saving)
#' @param provider LLM provider to use ("openai", "anthropic", or "openrouter") (default: "openrouter")
#' @param model Specific model to use (if NULL, uses default for provider)
#' @param temperature Sampling temperature (0-1)
#' @param api_key API key for the provider (if NULL, gets from environment)
#' @param additional_context Optional domain-specific context to help with annotation
#' @param batch_size Number of clusters to process in each LLM call (default: 20)
#' @param detail_level Level of detail for groupings: "broad", "detailed", or "very_detailed" (default: "broad")
#'
#' @return A data frame with original annotations and suggested cell groupings
#'
#' @examples
#' \dontrun{
#' # Basic usage - merge annotations with broad groupings
#' result <- merge_annotations("annotation_results.csv", "merged_results.csv")
#'
#' # Use detailed groupings
#' result <- merge_annotations(
#'   csv_path = "annotation_results.csv",
#'   output_path = "merged_detailed.csv",
#'   detail_level = "detailed",
#'   provider = "anthropic"
#' )
#' }
#'
#' @export
merge_annotations <- function(csv_path,
                             output_path = NULL,
                             provider = "openrouter",
                             model = "google/gemini-helium",
                             temperature = 0,
                             api_key = NULL,
                             additional_context = NULL,
                             batch_size = 20L,
                             detail_level = "broad") {
  tryCatch({
    result <- py_cassia$merge_annotations(
      csv_path = csv_path,
      output_path = output_path,
      provider = provider,
      model = model,
      temperature = as.numeric(temperature),
      api_key = api_key,
      additional_context = additional_context,
      batch_size = as.integer(batch_size),
      detail_level = detail_level
    )
    # Convert Python DataFrame to R data frame
    return(reticulate::py_to_r(result))
  }, error = function(e) {
    error_msg <- paste("Error in merge_annotations:", e$message, "\n",
                      "Python traceback:", reticulate::py_last_error())
    stop(error_msg)
  })
}


#' Merge All Annotation Levels
#'
#' Process all three detail levels (broad, detailed, very_detailed) and return a combined DataFrame
#' with all three grouping columns.
#'
#' @param csv_path Path to the CSV file containing cluster annotations
#' @param output_path Path to save the results (if NULL, returns DataFrame without saving)
#' @param provider LLM provider to use ("openai", "anthropic", or "openrouter") (default: "openrouter")
#' @param model Specific model to use (if NULL, uses default for provider)
#' @param temperature Sampling temperature (0-1)
#' @param api_key API key for the provider (if NULL, gets from environment)
#' @param additional_context Optional domain-specific context to help with annotation
#' @param batch_size Number of clusters to process in each LLM call (default: 20)
#'
#' @return A data frame with original annotations and all three grouping levels
#'
#' @examples
#' \dontrun{
#' # Process all grouping levels at once
#' result <- merge_annotations_all(
#'   csv_path = "annotation_results.csv",
#'   output_path = "merged_all_levels.csv",
#'   provider = "openrouter"
#' )
#' }
#'
#' @export
merge_annotations_all <- function(csv_path,
                                  output_path = NULL,
                                  provider = "openrouter",
                                  model = "google/gemini-helium",
                                  temperature = 0,
                                  api_key = NULL,
                                  additional_context = NULL,
                                  batch_size = 20L) {
  tryCatch({
    result <- py_cassia$merge_annotations_all(
      csv_path = csv_path,
      output_path = output_path,
      provider = provider,
      model = model,
      temperature = as.numeric(temperature),
      api_key = api_key,
      additional_context = additional_context,
      batch_size = as.integer(batch_size)
    )
    # Convert Python DataFrame to R data frame
    return(reticulate::py_to_r(result))
  }, error = function(e) {
    error_msg <- paste("Error in merge_annotations_all:", e$message, "\n",
                      "Python traceback:", reticulate::py_last_error())
    stop(error_msg)
  })
}


# =============================================================================
# Logging Configuration Functions
# =============================================================================

#' Set CASSIA Log Level
#'
#' Control the verbosity of CASSIA error and warning messages.
#' By default, CASSIA shows informational messages, warnings, and errors.
#' Use this function to adjust the level of detail in log output.
#'
#' @param level Character string specifying the log level. One of:
#'   \itemize{
#'     \item "DEBUG" - Show all messages including detailed debug info
#'     \item "INFO" - Show informational messages, warnings, and errors (default)
#'     \item "WARNING" - Show only warnings and errors
#'     \item "ERROR" - Show only errors
#'     \item "QUIET" - Suppress almost all messages
#'   }
#'
#' @return Invisible NULL. Called for side effects.
#'
#' @examples
#' \dontrun{
#' # Enable verbose debugging
#' set_log_level("DEBUG")
#'
#' # Show only errors (quiet mode)
#' set_log_level("ERROR")
#'
#' # Suppress all messages
#' set_log_level("QUIET")
#'
#' # Reset to default
#' set_log_level("INFO")
#' }
#'
#' @export
set_log_level <- function(level = "INFO") {
  if (is.null(py_cassia)) {
    stop("CASSIA Python environment not initialized. Please restart R or run library(CASSIA) again.")
  }

  valid_levels <- c("DEBUG", "INFO", "WARNING", "ERROR", "QUIET")
  level <- toupper(level)

  if (!level %in% valid_levels) {
    stop(paste("Invalid log level. Must be one of:", paste(valid_levels, collapse = ", ")))
  }

  py_cassia$set_log_level(level)
  invisible(NULL)
}

#' Get CASSIA Logger
#'
#' Get or create a CASSIA logger instance for custom logging.
#' This is primarily for advanced users who want to add custom log messages
#' that integrate with CASSIA's logging system.
#'
#' @param name Character string specifying the logger name.
#'   Will be prefixed with "CASSIA." automatically.
#'   Default is "CASSIA" for the root logger.
#'
#' @return A Python logging.Logger object
#'
#' @examples
#' \dontrun{
#' # Get the default CASSIA logger
#' logger <- get_logger()
#'
#' # Get a named logger for custom module
#' my_logger <- get_logger("my_analysis")
#' }
#'
#' @export
get_logger <- function(name = "CASSIA") {
  if (is.null(py_cassia)) {
    stop("CASSIA Python environment not initialized. Please restart R or run library(CASSIA) again.")
  }

  py_cassia$get_logger(name)
}

#' Show a Warning to the User
#'
#' Display a warning message that is always visible, regardless of log level.
#' Uses Python's warnings module to ensure visibility.
#'
#' @param message Character string containing the warning message to display.
#'
#' @return Invisible NULL. Called for side effects.
#'
#' @examples
#' \dontrun{
#' warn_user("This operation may take a long time with large datasets.")
#' }
#'
#' @export
warn_user <- function(message) {
  if (is.null(py_cassia)) {
    warning(paste("[CASSIA]", message))
    return(invisible(NULL))
  }

  py_cassia$warn_user(message)
  invisible(NULL)
}
