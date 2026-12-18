using MetaDrawAgentMcp;
using MetaDrawCli;
using Microsoft.Extensions.DependencyInjection;
using Microsoft.Extensions.Hosting;
using Microsoft.Extensions.Logging;

if (args.Length > 0)
    return await MetaDrawCliApp.RunAsync(args);

var builder = Host.CreateApplicationBuilder(args);

// stdout is the MCP protocol stream. Every log line must go to stderr.
builder.Logging.ClearProviders();
builder.Logging.AddConsole(options =>
{
    options.LogToStandardErrorThreshold = LogLevel.Trace;
});

builder.Services.AddSingleton(_ => new MetaDrawPipeClient(new MetaDrawPipeClientOptions()));
builder.Services.AddSingleton<IMetaDrawAgentClient>(provider => provider.GetRequiredService<MetaDrawPipeClient>());
builder.Services.AddSingleton<MetaDrawTools>();

builder.Services
    .AddMcpServer()
    .WithStdioServerTransport()
    .WithToolsFromAssembly();

await builder.Build().RunAsync();
return 0;

/// <summary>
/// Entry point: hands arguments to <see cref="MetaDrawCliApp"/> or hosts the MCP server on stdio. Both are
/// tested through the classes they call; the host wiring itself only runs as a process.
/// </summary>
[System.Diagnostics.CodeAnalysis.ExcludeFromCodeCoverage]
internal partial class Program { }
