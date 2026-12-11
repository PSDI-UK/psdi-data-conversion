# Contributing

This file contains information for people working on developing or maintaining this project, explaining the project structure, procedures used, and other information likely to be useful.

## Table of Contents

- [Git Workflow](#git-workflow)
- [Release Checklist and Procedure](#release-checklist-and-procedure)
  - [Approval requirements](#approval-requirements)
    - [Emergency change](#emergency-change)
    - [Bugfix or minor change](#bugfix-or-minor-change)
    - [Major change](#major-change)
    - [Non-local change](#non-local-change)
  - [How to publish a release](#how-to-publish-a-release)
- [Changelog](#changelog)
- [Editing Advice](#editing-advice)
  - [Adding File Format Converters](#adding-file-format-converters)
    - [Python Integration](#python-integration)
    - [Web App Integration](#web-app-integration)
  - [Debugging](#debugging)
  - [Running Unit Tests](#running-unit-tests)
- [Continuous Integration](#continuous-integration)
- [Publishing](#publishing)
  - [Package Setup](#package-setup)
  - [Initial Publication](#initial-publication)
  - [Publishing Updates](#publishing-updates)
  - [Project Management](#project-management)
- [Deployment](#deployment)
  - [How to deploy to the `production` environment](#how-to-deploy-to-the-production-environment)
  - [Further technical details](#further-technical-details)

## Git Workflow

This project uses a version of [GitLab Flow](https://about.gitlab.com/topics/version-control/what-is-gitlab-flow/) for its workflow. This uses two primary long-lived branches, `main` and `release`, plus short-lived feature and release candidate branches:

- `main` - This is the default and main working branch of the project. Day-to-day changes start from this branch and are merged back into it when ready. `main` is protected so that it can only be merged to via Pull Request.
- `release` - This is the branch that is used for deployments and publication of the project. It is periodically updated by a release candidate branch being created from `main`, tested, and merged into this when approved. `release` is protected so that it can only be merged to via Pull Request.
- Feature branches - These are used for day-to-day work. Feature branches are branched off of `main` and then worked on (usually by a single developer). They may be discarded if it's decided they are unneeded, or else if they're approved, they're merged back into `main` via a Pull Request. To avoid issues which can arise from feature branches being open too long and diverging from `main`, it is a good idea to aim for each to only represent a small, discrete change. A good target is approximately one day's worth of work, and only exceptionally should a feature branch be open for more than a week. The recommended naming convention for feature branches is `feature-<description-of-change>`, e.g. `feature-new-thing`. A GitHub workflow is set up to automatically create a PR into `main` for each feature branch created which follows this convention.
- Release candidate branches - These branches are used to bridge `main` and `release`. When it's time to prepare for a release, a release candidate branch is branched off of `main` to isolate it from any further changes. It then undergoes full testing, including manual testing of the web app. If any issues are identified which require fixing, the branch can be updated until all tests pass. Once this is the case, the branch is merged into `release` as well as back into `main` (so that any fixes made in it are also reflected there). The recommended naming convention for release candidate branches is `rc-<target-version-number>`, e.g. `rc-0.1.4`. A GitHub workflow is set up to automatically create a PR into `release` for each release candidate branch created which follows this convention.

## Release Checklist and Procedure

### Approval requirements

How much approval is needed for a release depends on the nature of it, with more extensive changes requiring more significant approval. Determine from the following sections which category the release best fits into, and follow the guidance there on testing and approval.

In all cases, it is assumed that all automated tests will pass for any release, and the deployment workflows are set up to ensure this.

#### Emergency change

In scenarios where the harm from waiting for normal approval for a change outweighs the risk of a problem occurring as a result of it, the change may be pushed through as an emergency change without upfront approval being needed. Some examples of situations where this might occur:

- Something in the deployed release has broken (perhaps due to an overlooked issue in a previous release, an external dependency changing or failing, etc.) and a fix is required for normal functionality to be restored
- A demonstration is planned on short notice which requires a new feature or bugfix, and approval isn't possible in time
- Legal compliance issues, such as GDPR violations which could incur fines based on the number of days in which the violation occurs

Depending on the scope of the change, an emergency change may also qualify as a non-local change and require reporting to the Change Advisory Board for consideration.

**Testing required:** All normal automated tests, and manual tests of any changes made

**Communication/approval required:** Alert the group of the need for the change as soon as it is discovered. No approval is needed upfront. Retroactive approval should be sought as soon as possible afterwards, with a decision made whether to approve or rollback the changes

#### Bugfix or minor change

When a change does not add a significant new feature, it may be classified as a bugfix or minor change, which requires less testing and approval than a full feature release. Some examples:

- A fix for a bug discovered in a previous release
- Updates to text, design, or documentation
- Optimisation (if significant enough to require its own release; otherwise it can be included with the next release)
- Addition of minor features, such as:
  - New command-line options which alter existing functionality
  - A new convenience library method
  - A new GUI option (e.g. a new type of accessibility control)
  - Changes to what information is logged
  - Anything else which the team agrees is minor enough to not require the full testing required by a major change (see below)

**Testing required:** All normal automated tests, including new automated tests for the change if applicable and possible, and manual tests of any changes made

**Communication/approval required:** Sign-off from at least one other team member and no objections

#### Major change

Releases of substantial new things that the project can do should require full approval from the team and thorough testing. Some examples:

- A new way to interact with a service, such as adding an API
- New functionality of a tool or service comparable in scope to existing functionality

**Testing required:** The test plan should be updated to thoroughly cover all new functionality. Automated tests should be added where possible, and all automated tests should pass. Manual testing should be performed initially by the developer, and subsequently by another, following the test plan and paying particular focus to newly-added functionality, with consideration for aspects which may have been overlooked in the test plan

**Communication/approval required:** Approval should be obtained from all team members (excepting those on holiday) with no objections (including objections that it would be best to wait for someone to return from holiday to get their approval)

#### Non-local change

A non-local change is a change which requires approval from the PSDI Change Advisory Board (CAB) before it can go ahead (or retrospectively in the case of emergency changes). This should be determined by consulting [the official guidance on determining the type of change](https://stfc365.sharepoint.com/:w:/r/sites/PSDI-Change/Shared%20Documents/General/Guidance%20Documents/Is%20it%20Local,%20Re-occurrent%20or%20Standard.docx?d=w7fb9aee38e0b4431a28858d94c9a3754&csf=1&web=1&e=qKxeff). If the change isn't a local change, it falls into this category, and should follow all guidance for changes which require CAB approval.

Non-local changes may overlap with emergency changes, and in that case require the lesser upfront testing and approval requirements of those. Otherwise, they require the same testing and approval as minor or major changes as appropriate, plus the approval of the CAB and any additional requirements requested by them.

### How to publish a release

The following tasks should be completed before merging a release candidate branch to `release`:

- Determine the target version based on the changes made:
  - If any breaking changes have been made (after version 1.0.0), the version will advance to the next major version - `X.Y.Z` to `(X+1).0.0`
  - Otherwise, if any features are added, or any breaking changes are made before version 1.0.0, the version will advance to the next minor version - `X.Y.Z` to `X.(Y+1).0`.
  - Otherwise, the version will advance to the next bugfix version - `X.Y.Z` to `X.Y.(Z+1)`.

- Create a release candidate branch with the name `rc-<target-version>` (e.g. `rc-1.2.3`), branched off of `main`. This should trigger an automated workflow to create a Pull Request from this branch to `release`. You may wish to edit the PR's name and/or description.

- Tagging of the release is handled by an automated workflow which determines the new version based on the previous version and the commit history, looking for any commits which indicate a feature addition or breaking change using [Angular convention](https://github.com/conventional-changelog/conventional-changelog/tree/master/packages/conventional-changelog-angular#commit-message-format). Since we don't practice this regularly, you'll need to make a commit with this style to indicate any feature additions or breaking changes (this can be done when updating the version in the next step):
  - If there are any breaking changes **after version 1.0.0 is first published**, start the commit's first line with "feat(release): ", followed by a brief description of the release in a single line, then a blank line, then start the third line with "BREAKING CHANGE: ", followed by a description of the breaking change(s). Use manual newlines if necessary to keep lines in this description to a maximum of 50 characters. E.g.:

    ```
    feat(release): Remove deprecated Functionality

    BREAKING CHANGE: Deprecated functions X, Y, and Z
    are now removed, in favor of new functions I, J,
    and K. Also added new feature Q and fixed bugs R
    and S
    ```

  - Otherwise, if there are any new features added, or breaking changes before version 1.0.0 is first published, do as above, except without "BREAKING CHANGE: " starting the third line, e.g.:

    ```
    feat(release): Added new feature X

    Also fixed bugs Y and Z
    ```

  - Otherwise, no special formatting is needed for a commit - the workflow will default to assuming a bugfix version incrementation when it doesn't see one of the two patterns above.

- Check that the project version is updated to the desired new version in all places it appears:
  - `CHANGELOG.md` (The top section should reflect the new version)

- Update the release date at the top of `README.md`

- Ensure that all automated tests and checks pass - these should be run automatically on the PR opened above

- Manually test the web interface. At this stage, it should be deployed to dev at https://data-conversion-dev.psdi.ac.uk/ (requires VPN to access), and it can be run locally as well
  - If there have been any changes to the Python backend, run a test that a file can be converted successfully and produces a proper log
  - If there have been any changes to the web frontend, check the appearance of the site to ensure that it looks as desired. Test the Accessibility page to ensure that changes there work properly, are saved when requested and apply to other pages

- Check that `CHANGELOG.md` is up-to-date with all changes in this version (including any fixes found to be necessary in the testing above). Any subsections for categories with no changes in this version can be removed to keep the file concise

If any of these tasks fail and require changes, make the needed changes and then recheck that all other tasks still pass. E.g. if testing the local web interface reveals a bug in the Python backend that needs to be fixed, ensure that all automated tests still pass after doing so

Then, follow the following steps to make the release:

1. Merge the pull request to `release`. The release candidate branch can be safely deleted. This should trigger an automated pipeline to tag, publish, and deploy and the new code.
2. After the above pipeline finishes, confirm that the changes are shown live on the staging site at https://data-conversion-staging.psdi.ac.uk/ by checking the version shown at the bottom of the Documentation page. If necessary, double-check that nothing has broken due to the slight changes in appearance between the dev and staging sites
3. Manually trigger the `Manual Trigger - Deploy to production cluster` workflow on the `release` branch to deploy the site from the staging to release environment, which will make the changes visible to users
4. After completion of the workflow, confirm that the changes are live on the production site at https://data-conversion.psdi.ac.uk/ by checking the version shown at the bottom of the Documentation page
5. Merge `release` into `main` via PR (obviously don't delete `release` - if it even gives you the option to, something has gone wrong in the project rulesets, so report this).

## Changelog

`CHANGELOG.md` should be used to keep a record of notable changes to the project. Trivial changes such as fixing typos, formatting, and minor refactoring (e.g. changing the name of a variable) do not need to be recorded. These changes should be sorted into appropriate sections as described below:

- **Breaking Changes:** Any changes which would result in previous integration with this project breaking and no longer being compatible with the new version (e.g. a command-line option is removed)

- **Deprecated Features:** Any features which are planned to be removed or changed in a breaking way in a future release (e.g. a command-line option will be removed soon, and perhaps an alternative way to achieve the same goal already exists)

- **New and Changed Functionality:** Anything new the project can do for the user

- **Bugfixes:** Any issues fixed

- **Testing Changes:** New unit tests or significant changes to existing tests, not including any incidental updates to tests which are necessary for other features already noted. E.g. if a test is implemented to ensure that a bugfix noted in this section works properly, that doesn't need to be noted

- **Documentation Changes:** Any notable updates to `README.md`, `CONTRIBUTING.md`, docstrings, and comments. This doesn't need to include incidental changes - for instance, if a new command-line option is added, it isn't necessary to make a separate note that documentation for it is added. However, if documentation was previously missing for an option and is now added, that should be noted

- **Formatting and Refactoring Changes:** Any notable non-functional changes to the code (e.g. "Changed all python variables to `snake_case`", "Refactored set of separate functions to use the same common code")

- **Stylistic Changes:** Non-functional changes to the aesthetic appearance of the web app or the formatting of text displayed to the user by the CLI (including logs)

- **Miscellaneous Changes:** Anything that doesn't fit into one of the above categories, such as project meta changes (e.g. "Implemented new GitHub workflow to lint JavaScript code")

A new section should be added to the CHANGELOG after each release, which can be temporarily named e.g. "Since v1.2.3" (the last release) until it is known whether the next release will increment the major, minor, or bugfix number in the version. As part of the release, this section should be renamed to the target version.

The below can be used as a template for new sections to be added to the Changelog with each new release. When a release is made, any sections without any entries can be removed to help keep the file concise:

```
## Since v...

### Breaking Changes

-

### Deprecated Features

-

### New and Changed Functionality

-

### Bugfixes

-

### Testing Changes

-

### Documentation Changes

-

### Formatting and Refactoring Changes

-

### Stylistic Changes

-

### Miscellaneous Changes

-

```

## Editing Advice

### Adding File Format Converters

If you wish to make a converter accessible by the CLI, you only need to follow the steps in the [Python Integration](#python-integration) section below. If you also wish to make it available in the web app, you will additionally have to follow the instructions in the [Web App Integration](#web-app-integration) section.

#### Python Integration

In the Python layer of the code, each file format converter is defined in its own package in the `psdi_data_conversion.converters` package. This package contains the following files:

- `__init__.py`
- `converter.py` (Defines a new converter class as a subclass of the `FileConverter` class defined in `psdi_data_conversion.converters.base`. This class has a `run` method which performs the conversion)
- `data.json` (Information about the converter and conversions it can perform)

See the `example` package here or one of the extant converter plugins for how this looks in practice.

A new converter can be integrated with the Python layer of the code through the following steps:

1. Install the project locally by cloning it or downloading the source, then installing by running the following command in the root directory of the project (ideally in a venv): `pip install --editable .[test]`. Installing in `--editable` mode is necessary here so the project source can be detected in the proper place by the scripts used in later steps. Installing the `[test]` dependencies is not strictly necessary, but will be if you want to run tests to ensure you don't break anything.

2. Run the script `psdi-data-convert-create-plugin <Plugin Name> [--label <label>] [--script]` to create a a basic plugin folder for the converter, when `<Plugin Name>` is the name of the converter plugin (e.g. "Open Babel"), `<label>` is the label for it (which will be used for the package name, among other things, e.g. `openbabel`), and the `--script` option will set it up to call a bash script to perform the conversion. To determine if you should use this option:
   - If the converter can be run through a Python library, don't add the `--script` option.
   - If the converter must be run through a separate executable, add the `--script` option. When a converter is defined this way, the `_convert(self)` method will be defined to execute a subprocess call to run the script defined in the class's `script` class variable, searching for it in the `psdi_data_conversion/scripts` directory. It will pass to it the fully-qualified input filename (`self.in_filename`) as the first argument, the fully-qualified output filename (`self.out_filename`) as the second argument, and then any flags defined in `self.data["to_flags"]` and `self.data["from_flags"]`.

3. (Optional) Set the class variables `info`, `allowed_flags`, and `allowed_options` to provide further information about the converter and its use - see the documentation of these variables in the `psdi_data_conversion.converters.base` module for further info on their structure and use.

4. Implement the `_convert(self)` method of the class with a call to the converter. This method must create the converted file at the location specified by the variable `self.out_filename` (which is provided fully qualified) and set the variables `self.out` and `self.err` with normal output and error output respectively (at minimum they must be set to empty strings).

5. (Optional) If the converter uses a script to run, add it in the `psdi_data_conversion/scripts` directory of the project, and set the `script` attribute of the converter class to the (unqualified) name of this script. If it requires an executable as well, add that to the `psdi_data_conversion/bin/<platform>` directory for the platform(s) you've compiled it for, and set the `required_bin` attribute of the converter class to the (unqualified) name of this executable.
   - If you include the binary and intend to redistribute the project with the binary installed, ensure you're in compliance with its licensing terms, which may require you to include a copy of the license, provide a means to access the source code, etc.

6. (Optional) If the converter might not be usable on all platforms (e.g. it requires a binary that only works on Linux), override the `can_be_registered(cls)` class method to implement an appropriate test on if the converter is usable - e.g. `return sys.platform.startswith("linux")` in the case of a converter that only works on Linux platforms.

7. After defining the converter's class, set the module-level variable `converter` to the class.

8. Next, edit the `data.json` file in the package to set information about the converter. Start by filling in the `converter.name`, `converter.desc`, `converter.info`, and `converter.url` entries. The `name` attribute of the class is the most important, as it will be what needs to be specified in the command-line to request this converter. `desc` is a brief description of the converter, `info` is more detailed information and usage notes, and `url` is an appropriate URL for it

9. If this converter supports any formats which are not listed in the `psdi_data_conversion/converters/formats.json` database file, add information on them here. Assign them IDs in the range 0-9999 and reference them using these IDs when filling out the rest of this file. The installation script will replace these with UUIDs when it's run.

10. Add lists of the IDs or UUIDs (in integer form) of the formats this converter fully supports (can be used as both input and output), supports as input only, and supports as output only to the `supported_formats`, `in_only_formats`, and `out_only_formats` entries respectively.

11. (Optional) The above step will cover the most common scenario for a converter's support for formats, allowing support for conversions of any of the `supported_formats` or `in_only_formats` to any of the `supported_formats` or `out_only_formats` (except for converting a format to itself). However, there may be cases where this is insufficient, e.g. there's one specific pair of formats the converter can't convert between.
    - For any conversions that would be covered by this mapping but aren't actually possible, add an entry for them in the `unsupported_conversions` list (see the example plugin's `data.json` for the structure of these entries).
    - For any conversions that aren't covered by this mapping but are possible, or any conversions where you want to add a `degree_of_success` note to be displayed when the user queries it, add an entry for them to the `supported_conversions` list (see the example plugin's `data.json` for the structure of these entries).

12. (Optional) If the converter (or the script used to run it) supports any flags or options ("flags" don't take arguments while "options" do) which apply only to some input/output formats, add information on them to the `in_flags`, `out_flags`, `in_options`, and `out_options` entries, along with lists of the IDs/UUIDs of formats each flag or option applies to (see the example plugin's `data.json` for the structure of these entries).

13. Once everything is set up, run the script `psdi-data-convert-install-plugins`, which will parse the information you've provided and add it to the primary datafile at `psdi_data_conversion/static/data/data.json` as well as update it as appropriate (e.g. assigning a UUID to the converter if you didn't already give it one)

14. The installation script will check if any extra formats added by a converter plugin share an extension with any formats already in the database, to check in case the format you're adding is in fact already in the database. If it detects that this is the case (and you haven't yet signalled that you're sure they're new), the installation step will not complete, and it will provide information on how to resolve this. If this happens, follow the provided steps, and then re-run the installation script.

It should now be functional for both the Python library and the CLI. The `psdi_data_conversion.converter` module parses all modules in the `converters` package to find converters, so if you've done everything correctly, it will find the new converter and register it for you. You can test that it is properly registered by using the CLI to run:

```bash
psdi-data-convert -l
```

Your new converter should appear, or else you will probably see an error message which will detail an exception raised when trying to register it.

Finally, it's good practice to add a unit test of the converter. You can do this by following the example of tests in `tests/converter_test.py`. If necessary, add a (small) file it can convert to the `test_data` folder, and implement a test that it can convert it to another format by adding a new method to the `TestConverter` class in this file. At its simplest, this method should look something like:

```python
    def test_c2x(self):
        """Run a test of the c2x converter on a straightforward `.pdb` to `.cif` conversion
        """

        self.get_input_info(filename="hemoglobin.pdb",
                            to="cif")

        # "from" is a reserved word so we can't set it as a kwarg in the function call above
        self.mock_form["from"] = "pdb"

        self.run_converter(name=CONVERTER_C2X)

        # Check that the input file has been deleted and the output file exists where we expect it to
        self.check_file_status(input_exist=False, output_exist=True)
```

Ensure that the method you add starts with `test_` so that it will be detected by `pytest`. The basic check here that the output file exists can be extended to check that the details of it are as expected.

It may also be useful to add a test that the converter fails when you expect it to. This can be done e.g. with a test method that looks like:

```python
    def test_xyz_to_inchi_err(self):
        """Run a test of the converter on an `.xyz` to `.inchi` conversion we expect to fail
        """

        self.get_input_info(filename="quartz_err.xyz",
                            to="inchi")

        # "from" is a reserved word so we can't set it as a kwarg in the function call above
        self.mock_form["from"] = "xyz"

        # Pass the `expect_code` argument to the call to run the converter. This causes it to check that when it runs,
        # the conversion process aborts with the provided error code
        self.run_converter(name=CONVERTER_OB,
                           expect_code=const.STATUS_CODE_GENERAL)

        # Check that the input and output files have properly been deleted
        self.check_file_status(input_exist=False, output_exist=False)
```

If the test is more complicated that this, you can implement a modified version of `self.run_converter` within the test method to perform the desired test. You can also check that output logs include the desired information by either opening the log filenames or using PyTest's `capsys` feature, which captures output to logs, stdout, and stderr.

You can then run the any tests you added, plus the existing test suite, through running the `pytest` command from the project's root directory.

#### Web App Integration

TODO: Write guide for adding converter to the web app.

List of necessary steps:

- Find/compile suitable Linux binary and upload it
- Write script to call binary
- New HTML file for conversion page.
- New associated JS file.

### Debugging

For debugging python issues, it's recommended to install the package in editable mode via pip. This sets it up so that the python source files are used in-place rather than copied to a separate install directory, meaning that changes to them will be reflected in runs without need for a new installation. This can be done through the following command (which also installs all optional packages):

```bash
pip install --editable '.[gui-test]'
```

### Running Unit Tests

The GUI unit tests require a web driver to be installed, and will install one if one isn't. To avoid repeated unnecessary API calls for the installation, you can set the environmental variable `DRIVER` when running tests to the location of your driver. This can be set to be automatically picked up by many IDEs by setting this in a `.env` file in the root of your project, e.g.:

```
DRIVER=~/.wdm/drivers/geckodriver/linux64/v0.36.0/geckodriver
```

To get the address of your driver, you can run the following in a Python terminal from within this projects virtual environment (after installing the `[gui-test]` optional dependencies):

```python
from webdriver_manager.firefox import GeckoDriverManager
driver_path = GeckoDriverManager().install()
print(f"Gecko driver installed to: {driver_path}")
```

## Continuous Integration

This project uses various GitHub workflows to perform Continuous Integration tasks. These can be found in the `.github/workflows` folder. The files which start with "ci-" are the directly-triggered workflows, and the files which start with "job-" are reusable workflows called by the former. These workflows handle the following tasks:

- Testing and scanning (triggered by pushes to `main`, `release`, `feature*`, and `rc*` branches)
- Periodic checks for updates to common assets
- Automatic creation of pull requests for `feature*` and `rc*` branches
- Automatic tagging, publishing, and deployment (by triggering a deploment workflow in an [external repository](https://github.com/PSDI-UK/psdi-data-conversion-deployment) of the `main` and `release` branches to the development, staging and production environments

See the comments within the files for further details. See also the [section on deployment](#deployment) for details specific to deployment tasks.

## Publishing

The Python library, CLI, and local GUI are published as a Python package via PyPI. This section describes how the package is set up and how it's published.

### Package Setup

The package's setup is defined in the `pyproject.toml` file. This defines the project's metadata as well as necessary information for its build system.

The package uses [Hatch](https://hatch.pypa.io/latest/) for its build backend, as it is simpler to configure than the classic [Setuptools](https://setuptools.pypa.io/en/latest/userguide/) and provides some useful extensibility.

The version of the package is set to be determined from the version control system, meaning on the release branch, the version will always match the latest tag. This alleviates us of having to manually maintain the version for the package to keep it correct, but does result in some quirks. It's a bit fussier to set up (though that's done now), and it makes the user take an extra step if they want to install from source but haven't cloned the repository - this is noted in the installation instructions in the README.

### Initial Publication

This section details the procedure for the initial publication of this package - now that this is complete, this section is left in for reference in case of future need.

First, it's necessary to install a couple required packages in order to build a Python package: `build` to build it and `twine` to upload it. These can be installed with pip via:

```bash
pip install --upgrade build twine
```

Alternatively, your system may require installing them via its package manager, e.g. via:

```bash
sudo apt install python3-build twine
```

First, test building the project to ensure that it's build correctly and includes the correct files. This can be done through:

```bash
python -m build
```

This will create a directory "dist" which contains two files: a tarball of the package source, and a compiled wheel. Inspect the tarball (e.g. with `tar tf dist/filename.tar.gz`) to confirm that it contains the desired files.

To upload, follow [this tutorial](https://packaging.python.org/en/latest/tutorials/packaging-projects/#uploading-the-distribution-archives), which first walks through a test upload to TestPyPI, and then provides the changes necessary to upload to PyPI proper.

### Publishing Updates

The `ci-release.yml` workflow is planned to publish any new releases to PyPI after the initial publication. This can be set up by uncommenting the relevant lines in this file, possibly updating the `job-publish-pypi.yml` to enable this (testing will be necessary), and setting up Trusted Publishing for the project on PyPI (see [guide](https://docs.github.com/en/actions/security-for-github-actions/security-hardening-your-deployments/configuring-openid-connect-in-pypi))

### Project Management

This project is published on PyPI at https://pypi.org/project/psdi-data-conversion/ and on TestPyPI at https://test.pypi.org/project/psdi-data-conversion/. Maintainers can manage the project through the "Manage" link on that page or from their own projects page.

The most important setting to be aware of here is Publishing -> Trusted Publisher Management. This is the system used to allow automatic publishing of releases from GitHub. It's set up so that the current project, organisation, environment, and workflow for publishing are approved. If any of these change, this will need to be updated by adding a new trusted publisher with the new settings (on both PyPI and TestPyPI) and removing the old one.

The management page can also be used to add or remove collaborators through the Collaborators tab. Generally the project on these sites doesn't require much maintenance, but at least a few active collaborators should be on it at all times to avoid getting locked out if someone is suddenly unavailable.

## Deployment

The `ci-main.yml`, `ci-release.yml` and `manual-deploy-production.yml` files in the `.github/workflows` directory house workflows which trigger a deployment workflow in the dedicated, private, [deployment repository](https://github.com/PSDI-UK/psdi-data-conversion-deployment). Ultimately these deploy the data conversion service to [Kubernetes](https://kubernetes.io/) clusters hosted in STFC. There are three clusters, each of which correspond to a different deployment _environment_ for the data conversion service. The three environments are `development`, `staging` and `production`. Deployment to `development`, `staging` and `production` is done from either the `main` or `release` branch. The table below indicates which branch deploys to which environment. The table also shows, for each environment:

- the URL on which the service is exposed once it is successfully deployed
- the accessibility of the service. Depending on the environment the service is either accessible to the _public_ at the specified URL,
  or accessible only to IP addresses within the _STFC and University of Southampton subnets_
- the trigger used to invoke the workflow which deploys the service from the source branch. Deployment is either _automatic_
  upon a commit to the source branch which passes the unit-tests job; or results from a _manual_ invocation of a workflow by a
  developer.

| Environment   | URL                                        | Accessibility                              | Source branch | Deployment trigger |
| ------------- | ------------------------------------------ | ------------------------------------------ | ------------- | ------------------ |
| `development` | https://data-conversion-dev.psdi.ac.uk     | STFC and University of Southampton subnets | `main`        | Automatic          |
| `staging`     | https://data-conversion-staging.psdi.ac.uk | STFC and University of Southampton subnets | `release`     | Automatic          |
| `production`  | https://data-conversion.psdi.ac.uk         | public                                     | `release`     | Manual             |

Thus the `main` is automatically deployed to the `development` environment, and the `release` branch is automatically deployed to the `staging`
environment. However deployment from the `release` branch to the `production` environment is a manual process. This is to allow developers to
manually check that the `release` version works correctly in the `staging` environment before deploying it to the `production` environment.
The checks to `staging` before deployment to `production` should echo those described in the above
section [Release Checklist and Procedure](#release-checklist-and-procedure).

Intergration between this public repository and the private deployment repository is exclusively mediated by a [GitHub App](https://docs.github.com/en/apps) with tightly restricted permissions. Once a deployment in whichever environment has been triggered the calling jobs waits for it to be completely before reporting the status of the downstream workflow. There is a [configurable](https://github.com/PSDI-UK/psdi-data-conversion/blob/b95e0739048bfb688287a95c728970bf2cd0f35c/.github/workflows/job-external-deployment.yml#L63) timeout, so if the workflow is either not triggered, or fails to report a status within that period (30 minutes by default) then the Action is marked as `failed`.

### How to deploy to the `production` environment

To trigger the workflow which deploys the service to the `production` environment, from the [main page of the repo](https://github.com/PSDI-UK/psdi-data-conversion)
navigate to [Actions](https://github.com/PSDI-UK/psdi-data-conversion/actions). Here you should see on the right a list of recent workflow
runs, including whether or not they are successful (as indicated by a green tick); and on the left you should see a list of all workflows.

The workflow which deploys the `release` branch to the `staging` environment is named `CI - Release`. As mentioned above, you should verify
that this workflow successfully deployed the `release` version to `staging` before considering deploying to `production`. If you click on the
latest workflow run of `CI - Release` then you can see a breakdown of the workflow into its constituent workflows. Note the `deploy-stfc-staging-k8s`
job. If this job is successful then the `release` version has been successfully deployed to `staging`.

Assuming this is the case, navigating back to [Actions](https://github.com/PSDI-UK/psdi-data-conversion/actions), note that there is a workflow
listed on the left named `Manual Trigger - Deploy to production cluster`. This is the workflow which must be invoked manually to deploy the `release`
version to the `production` environment. Clicking on the link to this workflow gives
[a list of recent invocations](https://github.com/PSDI-UK/psdi-data-conversion/actions/workflows/manual-deploy-production.yml) of the workflow.
Moreover, a light blue banner appears which says `This workflow has a workflow_dispatch event trigger` on the left and has a `Run workflow` button
on the right. To invoke the workflow, press this button, _select the `release` branch_ as the option for `Use workflow from` dropdown menu, and
then finally click the green `Run workflow` button. Once the workflow has been invoked you should be able to see its progress in real time on the
same page.

### Further technical details

The `ci-main.yml`, `ci-release.yml` and `ci-deploy-production.yml` workflows leverage the `job-external-deployment.yml` callable workflow to trigger the downstream deployment job in the dedicated external, private repository. The environment to be targeted for deployment is passed to this job workflow as an input parameter. Given a target environment `<env>`, the `job-external-deployment.yml` workflow will trigger a deployment in the specified Kubernetes cluster on STFC infrastructure. All related secrets required for deployment are hosted within an STFC Secrets management service.

The server can be configured by editing the environmental variables set in `Dockerfile`.
