using PkgTemplates


alcyon_package = Template(;
           user="your-GitHub-username",
           authors=["your-name"],
           plugins=[
               License(name="MIT"),
               Git(),
               GitHubActions(),
           ],
       )

alcyon_package("ThePackageName")
