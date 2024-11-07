import setuptools

setuptools.setup(
    name='propol',
    version='1.0',
    author='jaclew',
    description='no_description',
    packages=['propol'],
    entry_points= { 'console_scripts': ['propol=propol:main'] },
    scripts=['propol/propol.py','propol/global_functions.py','propol/build.py','propol/metadata.py','propol/align.py','propol/parse.py','propol/uniprot_to_sqlite.py']
)
