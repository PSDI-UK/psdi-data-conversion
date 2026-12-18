# Changelog for PSDI Data Conversion

## v0.5.0

### **Breaking Changes**

- The use of `None` or no argument for the method `get_converter_info` in the module `psdi_data_conversion.database` is now deprecated. The new method `get_all_converter_info` can be used for equivalent functionality
- The arguments of the method `get_possible_conversions` in the module `psdi_data_conversion.database` have been changed such that prior positional-argument use will now break - the "converter" argument has been added at the beginning. This has been done to normalise its signature with other similar methods, and to make it more generic so it can now filter on whatever information is or isn't provided, e.g.:
  - With only "in_format" and "out_format" supplied, will find possible converters
  - With only "in_format" supplied, will find possible converters and output formats

### New and Changed Functionality

- Added method `get_all_format_info` to the module `psdi_data_conversion.database`, which can be used to get a list of all formats, optionally filtered by support and role
- Added methods `get_possible_converters`, `get_possible_out_formats`, and `get_possible_in_formats` to the module `psdi_data_conversion.database`, which can be used to get converters, input formats, and output formats possible for a direct conversion
- The format and converter database will no longer be pruned by default

## v0.4.5

### Miscellaneous Changes

- Self-hosted JS and CSS bundles instead of getting them from CDNs

### Documentation Changes

- Added instructions to README.md for installing Atomsk and c2x locally if needed

## v0.4.4

### Miscellaneous Changes

- Self-hosted Lexend and Open Sans fonts as well

## v0.4.1

### New and Changed Functionality

- Added option to prevent clobbering of output files which already exist. This can be set with the `no_clobber=True` kwarg in the `run_converter` and `run_converter_chain` methods, or with `-n/--no-clobber` in the CLI
- Added option `--plain` to the CLI, which disables coloured text in output

### Bugfixes

- Resolved issue where it was undefined behaviour what would happen if the output file from a conversion already exists - the file will now be clobbered unless a flag is set to not clobber (see note in "New and Changed Functionality" above)
- Resolved issue where c2x and Atomsk converters required input files to have the standard expected filenames for their formats
- Fixed default binary path in the `c2x.sh` plugin script

### Dependency Changes

- Recompiled MacOS atomsk binary for latest MacOS versions

### Documentation Changes

- Added section on running chained conversions with the Python library to the README
- Added guidance on approval for changes to CONTRIBUTING.md
- Renamed plugin documentation file from `doc.md` to `README.md` so it stands out more to users
- Added `README.md` file to `psdi_data_conversion/bin` directory to explain the sources of the binaries
- Added `README.md` file to `psdi_data_conversion/scripts` directory to explain the scripts

### Miscellaneous Changes

- Switched to self-hosting fonts for GDPR compliance

## v0.4.0

### **Breaking Changes**

- The IDs of all formats, converters, and arguments have been changed from indices to UUIDs. This is necessary to allow new converter plugins to be added without fearing ID collisions. This has the following direct and indirect impacts which may require changes in code using the Python library or CLI:
  - All IDs of formats, converts, and arguments have been changed. The `doc` folder contains three `.json` files which list what these changes were, providing dicts of the old IDs to the new IDs, so these can be referenced to convert any IDs used to the new UUIDs
  - Some attributes of the `DataConversionDatabase` class returned by the method `psdi_data_conversion.database.get_database` have been deprecated, since the change from indices to UUIDs makes them non-functional or misleading. These are:
    - `d_converter_info` -> Renamed to `d_converter_info_from_name` (since now there's also a dict from ID). Previous name is still functional for now, but will give a deprecation warning
    - `l_converter_info` -> Fully deprecated. Functionality now replaced by `d_converter_info_from_id` (to look up by UUID) and `l_unsorted_converter_info` (to get an unsorted list, similar to using `list(self.d_converter_info_from_id.values())`)
    - `d_format_info` -> Renamed to `d_format_info_from_name` (since now there's also a dict from ID). Previous name is still functional for now, but will give a deprecation warning
    - `l_format_info` -> Fully deprecated. Functionality now replaced by `d_format_info_from_id` (to look up by UUID) and `l_unsorted_format_info` (to get an unsorted list, similar to using `list(self.d_format_info_from_id.values())`)
  - Some attributes of the `ConverterInfo` class returned by various methods in `psdi_data_conversion.database` to get information on a converter have been deprecated, since the change from indices to UUIDs makes them non-functional. These are:
    - `l_in_flag_info` -> Fully deprecated. Functionality now replaced by `d_in_flag_info` (to look up by UUID) and `l_unsorted_in_flag_info` (to get an unsorted list, similar to using `list(self.d_in_flag_info.values())`)
    - `l_out_flag_info` -> Ditto, replaced by `d_out_flag_info` and `l_unsorted_out_flag_info`
    - `l_in_option_info` -> Ditto, replaced by `d_in_option_info` and `l_unsorted_in_option_info`
    - `l_out_option_info` -> Ditto, replaced by `d_out_option_info` and `l_unsorted_out_option_info`
  - Since the graphs of the `ConversionsTable` class (`graph`, `supported_graph`, and `registered_graph`) don't support UUIDs as vertex IDs, they internally use indices for these vertices, which are generated at runtime. To support converting between UUIDs and vertex indices, the following dicts have been added to this class:
    - `d_indices_from_uuids`
    - `d_uuids_from_indices`
- The converter plugin Python files have been moved from `psdi_data_conversion.converters.{name}` to `psdi_data_conversion.converters.{name}.converter`
- The `ConversionQualityInfo` object returned by the method `psdi_data_conversion.database.get_conversion_quality` will now have attributes `in_format` and `out_format` always be `FormatInfo` objects, rather than the types of these matching the types of the formats input to this method
- The internals of the `FileConverter` base class from `psdi_data_conversion.converters.base` have been reworked alongside database changes. This results in most data about an individual converter being stored within its `meta` attribute now, which is of the new `FileConverterMeta` class. The old attributes remain as properties which reference these to avoid breaking existing code as much as possible, but as it's to be deprecated for properties to also be class methods, these will not be accessible from the class itself, and instead must be accessed from the `meta` attribute. That is:
  - `FileConverter.name` used to work, but now won't. Use `FileConverter.meta.name` instead (or equivalent with any subclass of `FileConverter`)
  - `x = FileConverter(); x.name` still works. `x.meta.name` can be equivalently be used, but isn't needed
- The `psdi_data_conversion.database` module has been refactored to provide a more consistent interface, which has resulted in some properties and kwargs changing name:
  - The `ArgInfo`, `ConverterInfo`, and `FormatInfo` now all inherit from a common `DBInfo` class with shared properties `id`, `name`, `description`, `info` (extended description), and `parent`. Some previously-existing properties have been renamed to one of these for consistencies (with deprecated aliases left behind until they're removed in a future version):
    - `ArgInfo.flag` is now `ArgInfo.name`
    - `FormatInfo.note` is now `FormatInfo.description`
  - Functions which accept a converter and/or file format(s) as arguments have been normalised to use the kwargs `converter`, `in_format`, `out_format`, and `file_format` (the latter for a format that could be either input or output) to refer to them, which will accept the converter/format specified by its name (if suitably unambiguous), ID/UUID, or `ConverterInfo`/`FormatInfo` object
- Similarly, functions in the `psdi_data_conversion.converter` module which previously took a converter `name` as a kwarg now take `converter` (which still accepts a name, but also an ID or `ConverterInfo` object)
- The default behaviour of the CLI when no converter is specified is now to use the 'auto' keyword to automatically determine a converter, rather than defaulting to 'Open Babel'. Since this functionality requires the input and output format to be uniquely specified (and can't rely on the converter requested to disambiguate them) some commands which previously worked under the assumption that Open Babel would be used for the conversion will no longer work, such as `psdi-data-convert file.mmcif -t pdb` - 'pdb' is ambiguous but Open Babel only supports one version of it, so when Open Babel was the default, this could be disambiguated. But with 'auto' as the default, it's necessary to know which variant is desired. Conversely, using 'auto' as the default allows conversions that Open Babel can't perform to now be run without specifying a converter.

### New and Changed Functionality

- The database structure has been reworked so that now converter plugins "own" all data specifically relevant to them, stored in the `data.json` file in their plugin folder. For the time being, the singular database file is still used on runtime, but rather than this file being maintained manually, it is now generated from the new script `psdi-data-convert-install-plugins`
  - The one piece of database information which isn't "owned" by converter plugins is the list of formats, since multiple converters can handle the same format in many cases, and allowing converters to own this information could result in different converters using different UUIDs for the same format. This is now stored in the file `psdi_data_conversion/converters/formats.json`
    - For formats which the converter supports but which do not already exist in the database, these can be provided in the "extra_formats" entry in its `data.json` file. The installation script will check in case any of these share an extension with a format already in the database. If any are found, the script will abort with an alert to double-check that these formats are new, and confirm if so
    - The `formats.json` database now has support for aliases - formats that represent the same file structure, but with a different expected extension. At present, aliases cannot be added through the "extra_formats" entry in a converter's `data.json` file, and must be added directly to the `formats.json` file
- The convenience script `psdi-data-convert-create-plugin` has been added to create a stub for a new converter plugin
- The database method `get_converter_info` can now be called without a `name` argument, and will return a list of info on all converters
- The database method `get_conversion_pathway` now returns a `ConversionPath` object, which is a subclass of `list`, instead of a simple list. This class has some additional methods to get the total weight of the path, a string name for it, and a check that the path is valid (in case it's manually changed)
- New database method: `get_possible_conversion_pathways`, which returns a list of `ConversionPath` pathways, filtered either to all which are equally-low-weight (default) or equally-short
- The converter info provided by queries to the database methods now contains member variables `supported` and `registered` indicating the status of the converter:
  - Both `False`: The converter is known to exist, but we currently provide no support for it
  - `supported==True`, `registered==False`: This package has a plugin ready to support this converter, but it cannot currently be used due to e.g. a required binary being missing which must be provided by the user
  - Both `True`: The converter is supported and ready to use
- `ConverterInfo`, `FormatInfo`, `FlagInfo`, `OptionInfo`, and individual converter classes now have a `uuid` property which provides the ID converted to a UUID class
- In order to help determine optimal conversion pathways when a direct conversion is not possible, conversions are now assigned weights in the database based on information loss and expected conversion time. These are now used in the shortest-path algorithm to determine indirect conversions
- Added method `run_converter_chain` to `psdi_data_conversion.converter`, which can run a chained conversion, either with a provided path or by determining an optimal chain from the source to target format
- The database used by the Python library now has support for format aliases - formats which represent the same file structure but with different extensions. This has the following practical changes for users:
  - When extensions are being checked (as is the default when formats are requested from the GUI), formats with any of the extensions used by an alias will be accepted. E.g. since "ent" is an alias for the "pdb" format, a bulk conversion of "pdb" files can include some with the "ent" extension without issue
  - When chained conversion pathways are requested, only the format arbirtarily labelled as "primary" will be used for intermediate formats (meaning that the user won't be offered multiple pathways which differ only by which extension the intermediate format uses)
- The 'auto' keyword has been added as an option to the `-w/--with` option of the CLI to specify a converter. When this is used, a converter will be automatically determined which can perform the desired conversion, using the same heuristics as are used to determine the best chained conversion pathways, but limited to only single-step conversions. This has the following requirements:
  - The output format must be unambiguously specified
  - The input format must be unambiguous for all input files
  - If input files of multiple formats are provided, the same converter must be able to handle a conversion of all of them to the output format
- The 'autochain' keyword (aliases 'autoc' and 'auto-chain') has been added as an option to the `-w/--with` option of the CLI to specify a converter. This works like 'auto', but if a single converter cannot perform the requested conversion, a chain conversion will be automatically determined and run. This has the same restriction as 'auto' that the input and output formats must be unambiguously specified, but not the limitation that a single converter must be able to perform all conversions if a list of files is provided
- Conversion chains may now be requested by providing the `--path` option to the CLI instead of `-w/--with`. This should be provided as an alternating series of converters and formats to specify the conversion pathway, e.g.: `-f <source_format> --path <converter 1> <intermediate format 1> [<converter 2> <intermediate format 2> ...] <converter N> -t <target_format>`. The source and target formats may alternatively be specified as the beginning and end of the `--path` rather than through `-f/--from` and `-t/--to`. Conversion chains run through the CLI are not yet compatible with converter-specific format arguments via `--to-flags`, `--to-options`, etc.
- Information on possible conversion chains may now be requested from the CLI by providing the `--lp/--lpaths/--listpaths` option, followed by the desired input and output format (both of which might be uniquely specified) to `-f/--from` and `-t/--to` respectively. `--lp` has modes "one", "best", and "shortest", which determine how many possible paths to output - just one, all equally-low-weight, and all-equally-short, respectively, e.g. `psdi-data-convert --lp shortest -f inchi -t 72959745128074324821901268400337732406`

### Bugfixes

- Fixed a CLI bug where if the user requested info about a conversion where one of the formats is ambiguous, they would be shown a stack trace instead of a helpful message
- Fixed a CLI bug where if requesting info on both a converter and format, the user would always be told that conversion to/from the format with this converter was not possible
- Fixed a bug where script file converters would use input arguments as both input/output arguments (none were yet supported, but would have caused issues with future support if not fixed)

### Stylistic and Interface Changes

- The output of the command-line interface and other scripts has been updated to use colors to highlight notable syntax (e.g. code snippets are shaded light yellow)
- Various messages output by the CLI have been improved to provide more useful information to the user (e.g. the message if it's run without any arguments will now display some example commands)
- Added note to the GUI about chained conversions being possible with the CLI
- Cleaned up various text and typos in the GUI
- Hid notes for mobile users on the GUI when not using a mobile browser

### Formatting and Refactoring Changes

- Renamed the "format" key in database files "cx_format" for clarity

### Documentation Changes

- Fixed incorrect output type in documentation for database methods `get_in_format_args` and `get_out_format_args`
- Improved the error output for the database method `get_converter_info` if the converter name is not recognised, providing a list of known names
- Added sections to the README discussing new chained conversion functionality
- Added file `psdi_data_conversion/converters/doc.md`, which documents the structure of converter plugins

### Testing Changes

- Tests which reference specific formats have been changed to reference format IDs to avoid potentially breaking in the future if/when new formats are added with clashing names (with the exception of tests where the specific goal is to test using other methods of referencing formats)
- Various unit tests have been split to better represent one test case per test
- The subtests feature introduced in `pytest` 9.0 is now used in various tests, primarily to label different aspects of test cases and allow all these aspects to be tested even if one fails. Compatibility with earlier versions of `pytest` is maintained by implementing a fallback of using the `subtests` fixture as an empty context manager, which results in a failure of any subtest immediately failing the whole test if earlier versions of `pytest` are used
  - As subtests are a new feature, they aren't yet well-supported by many tools which interface with `pytest`. Notably, VSCode's test runner will report a test as passed even if subtests are failed. We've implemented a workaround for this in `conftest.py`, though there are reports that this workaround breaks `junit` output of `pytest`. This isn't likely to be an issue for this project, but there may be other unreported side-effects of this workaround, so it can be reconsidered if other issues are found

## v0.3.26

### Miscellaneous Changes:

- Updated TLS certificate
- Fixed some syntax errors in GitHub workflows

## v0.3.25

### Miscellaneous Changes:

- Removed outage banner

## v0.3.26

### Miscellaneous Changes:

- Updated TLS certificate
- Fixed some syntax errors in GitHub workflows

## v0.3.23

### Bugfixes

- Fixed light-mode/dark-mode toggle button functionality, which was causing the site to break when toggling into dark mode

### Testing Changes

- Updated test data to use newest version of Open Babel

## v0.3.19

### Documentation Changes:

- Updating text on package documentation intro page to no longer state it's a WIP and explain the purpose of the package doc
- Misc. fixes to code samples in documentation

## v0.3.17

### Miscellaneous Changes:

- Lowered Python requirement to 3.11, since this allows all functionality a user doing a local install should need. Still using 3.12 for deployment, since it has better security for unpacking archive files

## v0.3.16

### Documentation Changes

- Update README to display quick links at top

## v0.3.13

### Miscellaneous Changes

- Display code repo in project details now that it will be public

## v0.3.11

### Bugfixes

- In deployment, set all logs to be output unbuffered so they should be properly captured by Kibana

### Miscellaneous Changes

- Updated to use new deployment workflow with private deployment repo connected to STFC runners

## v0.3.7

### Bugfixes

- Fixed bug where conversions weren't being logged in service mode
- Fixed improper logging of input/output options when Open Babel conversions are called through the GUI
- Fixed checks on validity of Open Babel input/output flags/options

### Miscellaneous Changes

- Fixed bug with previous certificates which was resulting them being flagged as invalid by stricter browsers

## v0.3.6

### Miscellaneous Changes

- Updated certificates for web deployment (no change to pypi deployment)

## v0.3.5

### Bugfixes

- Fixed functionality of format-selection page on mobile browsers

## v0.3.4

### Stylistic Changes

- Updated page titles to new standardised PSDI format

## v0.3.3

### Stylistic Changes

- Each page of the GUI now has a unique title

## v0.3.2

### Bugfixes

- Removed incorrect underline under "archives" on Conversion page when it doesn't have a tooltip

## v0.3.1

### New and Changed Functionality

- The light-mode/dark-mode toggle button and Accessibility settings now play more nicely together, with the latest used taking precedence
- Added login functionality via Keycloak using a link in the GUI header (only in service mode). When running in service mode, logged out users will now be unable to convert archives of files and will have a reduced file size limit. This is also accompanied by appropriate text updates in the guidance, including tooltips for the use of archives and maximum file size

### Bugfixes

- Fixed requirements for generating documentation

### Formatting and Refactoring Changes

- All pages are now served via templates rendered with Flask, using inheritance to reduce code duplication
- Service mode and Production mode are now handled by variables used by Flask, not CSS stylings

### Bugfixes

- On the Accessibility page of the GUI, the "Default" options now properly show the default stylings rather than the current
- Fixed potential error with building the Docker image locally if the uploads/downloads directories already exist
- Fixed bug in testing where elements weren't properly scrolled into view

## v0.2.4

### Bugfixes

- Fixed false warnings which said that every format option was unsupported

## v0.2.3

### New and Changed Functionality

- When listing formats supported by a given converter in the command-line interface, the description of each format will also be shown in the table
- A warning will now be printed to stderr and logged if an unrecognised format flag or option is provided for conversion with Open Babel

### Bugfixes

- Fixed coordinate generation quality not being properly logged

### Documentation Changes

- Fixed help for the "--from-flags", "--from-options" etc. command-line options to properly describe how values should be provided for them
- Add note to README about how to submit feedback and missing formats/conversion
- Updated README discussion of format IDs and disambiguated names, and provided more information about how to get IDs when formats are listed or when an ambiguous conversion is requested

## v0.2.2

### Bugfixes

- Fixed bug where c2x and Atomsk converters would fail if the current working directory wasn't the base directory of the project

### Testing Changes

- Disabled automated MacOS testing, which started failing due to an update on GitHub's end, while we decide how to fix it

## v0.2.1

### Bugfixes

- Fixed bug where when a conversion pathway is requested which turns out to be impossible, an exception is thrown instead of `None` being returned
- The logging level in the production deployment will now properly be INFO, while it will be DEBUG in the dev deployment
- Fixed the label for formats supporting 3D coordinates, which was unintentionally a duplicate of the 2D label
- Fixed crash when requesting info on a conversion which is impossible even with chained conversions

### Documentation Changes

- Added file `doc/conversion_chaining.md`, which explains the thought process behind the algorithm we (intend to) use for finding the best chained conversion

## v0.2.0

### New and Changed Functionality

- Changed the keyword arguments `upload_dir` and `download_dir` to `input_dir` and `output_dir` respectively
- Formats can now be specified case-insensitively
- When requesting details on a format through the command-line interface, details will be provided on which molecular properties it supports (e.g. whether or not it supports connections information)
- Added function `database.get_conversion_pathway` which can be used to get possible conversion routes between formats a direct conversion isn't possible with any converter
- When requesting details on two formats through the command-line interface and a direct conversion between them is not possible, a possible chain conversion will now be recommended

### Bugfixes

- Fixed bug where the `input_dir` keyword argument for `run_converter` was being ignored
- Fixed bug where the local-mode-only text was incorrectly appearing on the report page in service mode

### Testing Changes

- Excluded GUI modules from the calculating unit test coverage which can't be measured by the tool
- Added automated test that the production deployment is working on a schedule and after deploying to it

### Documentation Changes

- The Documentation page of the GUI now shows the mode that's being run, the most recent tag, and the SHA of the most recent commit (if this isn't the latest tagged commit)
- Updated release procedure and checklist in `CONTRIBUTING.md` to reflect current procedure

### Formatting and Refactoring Changes

- Changed Documentation and Accessibility pages of the GUI to work as Flask templates
- Cleaned up Flask files to not be all in one module
- Changed the database functionality to store possible conversions as a graph instead of a table
- Dockerfile now builds from `pyproject.toml`, with the now-unused `requirements.txt` removed

### Stylistic Changes

- Reformatted pages of the GUI/web app to use a two panel display, with instructions for components in boxes alongside them

## v0.1.7

### New and Changed Functionality

- Version, SHA, and service/prod modes now always shown in new About section on the Documentation page

### Documentation Changes

- Added information about deployment to CONTRIBUTING.md

### Bugfixes

- Environmental variable indicating dev or production mode should now be properly set for the deployed service

## v0.1.6

### New and Changed Functionality

- SHA banner at the bottom of home page now preferentially shows the version, only showing the SHA if the current version doesn't match the last tag

### Bugfixes

- Fixed bug which was blocking deployment to production

## v0.1.0

Initial public release. Features included:

- Online server functionality
- Locally-hosted server
- Command-line interface
- Python library
