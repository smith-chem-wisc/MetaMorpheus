using System;
using System.Windows;
using EngineLayer;
using GuiFunctions.MetaDraw.AgentBridge;

namespace MetaMorpheusGUI
{
    /// <summary>
    /// Interaction logic for App.xaml
    /// </summary>
    public partial class App : Application
    {
        protected override void OnStartup(StartupEventArgs e)
        {
            base.OnStartup(e);

            MetaDrawLaunchOptions options = MetaDrawLaunchOptions.Parse(e.Args);

            try
            {
                if (options.MetaDrawOnly)
                {
                    // MetaDraw is a normal window that usually sits beside MainWindow. For an
                    // agent launch there is no shell, so bootstrap the shared state directly.
                    GlobalVariables.SetUpGlobalVariables();
                    ShutdownMode = ShutdownMode.OnLastWindowClose;

                    var metaDraw = new MetaDraw(options.Files);
                    MainWindow = metaDraw;
                    metaDraw.Show();
                    return;
                }

                // MainWindow owns the normal bootstrap, including SetUpGlobalVariables.
                var mainWindow = new MainWindow();
                MainWindow = mainWindow;
                mainWindow.Show();
            }
            catch (Exception exception)
            {
                MessageBox.Show(
                    "MetaMorpheus could not start: " + exception.Message,
                    "MetaMorpheus",
                    MessageBoxButton.OK,
                    MessageBoxImage.Error);
                Shutdown(1);
            }
        }
    }
}
