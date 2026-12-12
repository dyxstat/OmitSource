// On standard GitHub project sites the host and first path segment identify the repository.
const host = location.hostname;
const project = location.pathname.split("/")[1];
if (host.endsWith(".github.io") && project && !project.includes(".")) {
  const link = document.getElementById("repo-link");
  link.href = "https://github.com/" + host.slice(0, -10) + "/" + project;
  link.textContent = "GitHub";
}
